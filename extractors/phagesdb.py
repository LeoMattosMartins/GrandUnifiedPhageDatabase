import asyncio
import json
import logging
from pathlib import Path
from typing import Dict, Any, List, Optional
import httpx
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq

from core.base import BasePhageExtractor, resilient_async_call
from core.validation import NormalizedPhageRecord, QuarantineEngine
from core.taxonomy import NCBITaxonomyResolver

logger = logging.getLogger("upd_aggregator")

class PhagesDBExtractor(BasePhageExtractor):
    def __init__(self, limit: Optional[int] = None, taxonomy_resolver: Optional[NCBITaxonomyResolver] = None):
        self.limit = limit
        self.taxonomy_resolver = taxonomy_resolver
        self.semaphore = asyncio.Semaphore(3)

    async def fetch_raw_data(self, staging_dir: Path) -> Path:
        """Asynchronously downloads source data from PhagesDB API to local storage."""
        raw_dir = staging_dir / "raw" / "phagesdb"
        import shutil
        if raw_dir.exists():
            shutil.rmtree(raw_dir)
        raw_dir.mkdir(parents=True, exist_ok=True)
        
        url = "https://phagesdb.org/api/phages/"
        page_size = 100
        params = {"page_size": page_size}
        
        logger.info("Starting PhagesDB raw data ingestion...")
        
        records_fetched = 0
        page_num = 1
        
        async with httpx.AsyncClient(timeout=30.0) as client:
            logger.info(f"Fetching PhagesDB page {page_num}: {url}")
            
            async def _fetch_first_page():
                async with self.semaphore:
                    response = await client.get(url, params=params)
                    response.raise_for_status()
                    return response.json()
                    
            try:
                data = await resilient_async_call(_fetch_first_page)
            except Exception as e:
                logger.error(f"Failed to fetch PhagesDB page 1: {e}")
                raise e
                
            count = data.get("count", 0)
            results = data.get("results", [])
            
            out_file = raw_dir / f"page_{page_num:04d}.json"
            with open(out_file, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)
                
            records_fetched += len(results)
            url = data.get("next")
            page_num += 1
            
            import math
            from tqdm import tqdm
            
            total_pages = math.ceil(count / page_size) if count else 1
            if self.limit:
                total_pages = min(total_pages, math.ceil(self.limit / page_size))
                
            pbar = tqdm(total=total_pages, initial=1, desc="Downloading PhagesDB pages")
            
            while url:
                if self.limit and records_fetched >= self.limit:
                    logger.info(f"PhagesDB limit of {self.limit} reached. Stopping download.")
                    break
                
                logger.info(f"Fetching PhagesDB page {page_num}: {url}")
                
                async def _fetch_page(target_url=url):
                    async with self.semaphore:
                        response = await client.get(target_url)
                        response.raise_for_status()
                        return response.json()
                        
                try:
                    data = await resilient_async_call(_fetch_page)
                except Exception as e:
                    logger.error(f"Failed to fetch PhagesDB page {page_num}: {e}")
                    pbar.close()
                    raise e
                    
                results = data.get("results", [])
                if not results:
                    break
                    
                out_file = raw_dir / f"page_{page_num:04d}.json"
                with open(out_file, "w", encoding="utf-8") as f:
                    json.dump(results, f, indent=2)
                    
                records_fetched += len(results)
                url = data.get("next")
                page_num += 1
                pbar.update(1)
                
                if self.limit and records_fetched >= self.limit:
                    break
            
            pbar.close()
            
        logger.info(f"Finished PhagesDB ingestion. Downloaded {records_fetched} raw records in {page_num-1} pages.")
        return raw_dir

    def transform_to_parquet(self, raw_path: Path, output_path: Path) -> Path:
        """Parses raw files into intermediate strongly typed Parquet tables."""
        logger.info("Starting PhagesDB transform to Parquet...")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        quarantine_dir = output_path.parent.parent / "quarantine"
        
        # Load taxonomy resolver if not injected
        resolver = self.taxonomy_resolver
        if not resolver:
            resolver = NCBITaxonomyResolver(output_path.parent.parent / "taxonomy_cache.sqlite")
        
        # Read raw json files
        json_files = sorted(raw_path.glob("page_*.json"))
        
        records_processed = 0
        validated_records: List[Dict[str, Any]] = []
        
        # Setup an event loop to run async host taxonomy resolution
        try:
            loop = asyncio.get_event_loop()
        except RuntimeError:
            loop = asyncio.new_event_loop()
            asyncio.set_event_loop(loop)
            
        from tqdm import tqdm
        for jfile in tqdm(json_files, desc="Parsing PhagesDB JSON pages"):
            if self.limit and records_processed >= self.limit:
                break
                
            with open(jfile, "r", encoding="utf-8") as f:
                records = json.load(f)
                
            for raw_rec in records:
                if self.limit and records_processed >= self.limit:
                    break
                
                try:
                    # Construct record mapping
                    phage_name = raw_rec.get("phage_name") or ""
                    
                    # Accession preference: refseq_accession, then genbank_accession
                    accession = raw_rec.get("refseq_accession") or raw_rec.get("genbank_accession") or ""
                    if not accession or accession == "None":
                        # If both are empty, let's try other keys
                        accession = raw_rec.get("genbank_accession") or ""
                    accession = accession.strip()
                    
                    # Parse lifestyle
                    is_temperate = False
                    pcluster = raw_rec.get("pcluster")
                    if isinstance(pcluster, dict):
                        is_temperate = pcluster.get("temperate", False)
                    
                    lifestyle = "TEMPERATE" if is_temperate else "LYTIC"
                    
                    # Parse length and gc
                    genome_length = raw_rec.get("genome_length") or 0
                    gc_percent = 0.0
                    try:
                        gc_val = raw_rec.get("gcpercent")
                        if gc_val is not None:
                            gc_percent = float(gc_val)
                    except ValueError:
                        pass
                    
                    # Host details
                    host_info = raw_rec.get("isolation_host") or {}
                    host_genus = host_info.get("genus") or ""
                    host_species = host_info.get("species") or ""
                    host_strain = host_info.get("strain_name") or ""
                    
                    host_name = f"{host_genus} {host_species}".strip()
                    host_taxid = None
                    
                    # Resolve host taxonomy synchronously if host name exists
                    if host_name:
                        host_taxid = resolver.resolve_host_taxid_sync(host_name)
                    
                    # Build geographic location
                    city = raw_rec.get("found_city") or ""
                    state = raw_rec.get("found_state") or ""
                    country = raw_rec.get("found_country") or ""
                    loc_parts = [p.strip() for p in [city, state, country] if p and p.strip()]
                    geo_loc = ", ".join(loc_parts) if loc_parts else None
                    isolation_country = country.strip() if country else None
                    
                    # Build raw attributes for semi-structured metadata
                    raw_attrs = {
                        "cluster": pcluster.get("cluster") if isinstance(pcluster, dict) else None,
                        "subcluster": (raw_rec.get("psubcluster") or {}).get("subcluster") if isinstance(raw_rec.get("psubcluster"), dict) else None,
                        "morphotype": raw_rec.get("morphotype"),
                        "found_year": raw_rec.get("found_year"),
                        "finder_name": raw_rec.get("finder_name"),
                        "fasta_file": raw_rec.get("fasta_file")
                    }
                    # Filter out None values
                    raw_attrs = {k: v for k, v in raw_attrs.items() if v is not None}
                    
                    # Prepare validation inputs
                    val_dict = {
                        "phage_name": phage_name,
                        "ncbi_accession": accession,
                        "ncbi_taxid": None, # Will remain empty for PhagesDB as PhagesDB doesn't store phage tax_id directly
                        "lifestyle": lifestyle,
                        "genome_length": int(genome_length),
                        "gc_content": float(gc_percent),
                        "isolation_host_taxid": host_taxid,
                        "host_genus": host_genus or None,
                        "host_species": host_species or None,
                        "host_strain": host_strain or None,
                        "source_db_name": "PhagesDB",
                        "source_internal_id": str(raw_rec.get("phage_name")),
                        "geographic_location": geo_loc,
                        "isolation_country": isolation_country,
                        "publication_doi": None,
                        "raw_attributes": raw_attrs
                    }
                    
                    # Validate
                    validated_record = NormalizedPhageRecord(**val_dict)
                    record_dict = validated_record.model_dump()
                    # Serialize raw_attributes to a JSON string for Parquet storage compatibility
                    record_dict["raw_attributes"] = json.dumps(record_dict["raw_attributes"])
                    validated_records.append(record_dict)
                    records_processed += 1
                    
                except Exception as ex:
                    # Quarantine failed validation records
                    errors_list = []
                    if hasattr(ex, "errors"):
                        errors_list = ex.errors()
                    else:
                        errors_list = [{"msg": str(ex), "type": "value_error"}]
                        
                    QuarantineEngine.quarantine_record(
                        source_db_name="PhagesDB",
                        raw_data=raw_rec,
                        errors=errors_list,
                        context={"file": str(jfile.name), "phage_name": raw_rec.get("phage_name")},
                        quarantine_dir=quarantine_dir
                    )
        
        # Write to Parquet using Polars
        schema = {
            "phage_name": pl.String,
            "ncbi_accession": pl.String,
            "ncbi_taxid": pl.Int64,
            "lifestyle": pl.String,
            "genome_length": pl.Int64,
            "gc_content": pl.Float64,
            "isolation_host_taxid": pl.Int64,
            "host_genus": pl.String,
            "host_species": pl.String,
            "host_strain": pl.String,
            "source_db_name": pl.String,
            "source_internal_id": pl.String,
            "geographic_location": pl.String,
            "isolation_country": pl.String,
            "publication_doi": pl.String,
            "raw_attributes": pl.String
        }
        
        if validated_records:
            df = pl.DataFrame(validated_records, schema=schema)
            # Write to parquet
            df.write_parquet(output_path)
            logger.info(f"PhagesDB transformation complete. Saved {len(validated_records)} validated records to {output_path}")
        else:
            logger.warning("No records successfully validated for PhagesDB.")
            # Write empty dataframe with schema structure using Polars
            df = pl.DataFrame([], schema=schema)
            df.write_parquet(output_path)
            
        return output_path
