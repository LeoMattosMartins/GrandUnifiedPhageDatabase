import concurrent.futures
import logging
from pathlib import Path
import json
from typing import Dict, Any, List, Optional
import httpx
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq
from Bio import SeqIO

from core.base import BasePhageExtractor, resilient_sync_call, resilient_async_call
from core.validation import NormalizedPhageRecord, QuarantineEngine
from core.taxonomy import NCBITaxonomyResolver

logger = logging.getLogger("upd_aggregator")

class BVBRCExtractor(BasePhageExtractor):
    def __init__(self, limit: Optional[int] = None, taxonomy_resolver: Optional[NCBITaxonomyResolver] = None, max_workers: int = 4):
        self.limit = limit
        self.taxonomy_resolver = taxonomy_resolver
        self.max_workers = max_workers
        self.default_accessions = ["NC_001416", "NC_001422", "NC_000866", "NC_001604", "NC_003224"]

    async def fetch_raw_data(self, staging_dir: Path) -> Path:
        """Downloads phage genome accessions from BV-BRC API and downloads their GenBank files."""
        raw_dir = staging_dir / "raw" / "bvbrc"
        import shutil
        if raw_dir.exists():
            shutil.rmtree(raw_dir)
        gbk_dir = raw_dir / "genbank"
        gbk_dir.mkdir(parents=True, exist_ok=True)
        
        logger.info("Starting BV-BRC raw data ingestion...")
        
        # 1. Fetch genome accessions from BV-BRC API
        accessions = []
        async def _fetch_list() -> List[str]:
            # Fetch viral genomes (superkingdom=Viruses)
            url = "https://www.bv-brc.org/api/genome/?eq(superkingdom,Viruses)&limit=100&http_accept=application/json"
            async with httpx.AsyncClient(timeout=30.0) as client:
                response = await client.get(url)
                response.raise_for_status()
                data = response.json()
                accs = []
                for genome in data:
                    name = (genome.get("genome_name") or "").lower()
                    # Filter for genomes containing "phage"
                    if "phage" in name or "bacteriophage" in name:
                        # Extract genbank accession(s)
                        acc_str = genome.get("genbank_accessions") or genome.get("accession")
                        if acc_str and acc_str != "-":
                            # Split multiple accessions by comma/semicolon and take first
                            first_acc = acc_str.replace(";", ",").split(",")[0].strip()
                            if first_acc:
                                accs.append(first_acc)
                return accs

        try:
            accessions = await resilient_async_call(_fetch_list)
        except Exception as e:
            logger.warning(f"Could not retrieve accessions from BV-BRC API: {e}. Using default accessions.")
            
        if not accessions:
            accessions = self.default_accessions
            
        # Limit processing
        if self.limit:
            accessions = accessions[:self.limit]
        else:
            accessions = accessions[:10]
            logger.info(f"No limit specified. Capping BV-BRC download at {len(accessions)} accessions for safety.")

        logger.info(f"Scheduled download of {len(accessions)} GenBank files from NCBI Nuccore (BV-BRC source).")

        # 2. Download GBK files in parallel using ThreadPoolExecutor (max 4 workers)
        def _download_gbk(acc: str) -> Path:
            out_file = gbk_dir / f"{acc}.gb"
            
            def _fetch():
                url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&retmode=text&rettype=gb"
                with httpx.Client(timeout=30.0) as client:
                    resp = client.get(url)
                    resp.raise_for_status()
                    content = resp.text
                    if "LOCUS" not in content:
                        raise ValueError(f"Invalid GenBank format returned for accession {acc}")
                    with open(out_file, "w", encoding="utf-8") as f:
                        f.write(content)
                return out_file

            return resilient_sync_call(_fetch)

        from tqdm import tqdm
        with concurrent.futures.ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            future_to_acc = {executor.submit(_download_gbk, acc): acc for acc in accessions}
            for future in tqdm(concurrent.futures.as_completed(future_to_acc), total=len(accessions), desc="Downloading BV-BRC GenBank files"):
                acc = future_to_acc[future]
                try:
                    path = future.result()
                    logger.info(f"Successfully downloaded GenBank for BV-BRC: {acc} -> {path}")
                except Exception as exc:
                    logger.error(f"BV-BRC accession {acc} generated an exception: {exc}")

        logger.info("Finished BV-BRC raw data download.")
        return raw_dir

    def _calculate_gc(self, seq) -> float:
        """Safe GC content calculation compatible with all biopython versions."""
        try:
            from Bio.SeqUtils import gc_fraction
            return gc_fraction(seq) * 100.0
        except ImportError:
            s = str(seq).upper()
            gc_count = s.count('G') + s.count('C')
            total = len(s)
            return (gc_count / total * 100.0) if total > 0 else 0.0

    def transform_to_parquet(self, raw_path: Path, output_path: Path) -> Path:
        """Parses raw files into intermediate strongly typed Parquet tables."""
        logger.info("Starting BV-BRC transform to Parquet...")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        quarantine_dir = output_path.parent.parent / "quarantine"
        
        # Load taxonomy resolver
        resolver = self.taxonomy_resolver
        if not resolver:
            resolver = NCBITaxonomyResolver(output_path.parent.parent / "taxonomy_cache.sqlite")
            
        gbk_dir = raw_path / "genbank"
        gb_files = sorted(gbk_dir.glob("*.gb"))
        
        validated_records: List[Dict[str, Any]] = []
        
        import asyncio
        try:
            loop = asyncio.get_event_loop()
        except RuntimeError:
            loop = asyncio.new_event_loop()
            asyncio.set_event_loop(loop)

        from tqdm import tqdm
        for gb_file in tqdm(gb_files, desc="Parsing BV-BRC GenBank files"):
            try:
                for record in SeqIO.parse(str(gb_file), "genbank"):
                    try:
                        acc = record.id
                        if not acc and record.annotations.get("accessions"):
                            acc = record.annotations["accessions"][0]
                            
                        phage_name = record.description or record.name or acc
                        gc_val = self._calculate_gc(record.seq)
                        
                        host_name = ""
                        host_genus = ""
                        host_species = ""
                        host_strain = ""
                        geo_loc = None
                        country = None
                        phage_taxid = None
                        
                        for feature in record.features:
                            if feature.type == "source":
                                qualifiers = feature.qualifiers
                                
                                for db_xref in qualifiers.get("db_xref", []):
                                    if db_xref.startswith("taxon:"):
                                        try:
                                            phage_taxid = int(db_xref.split(":")[1])
                                        except ValueError:
                                            pass
                                
                                if "host" in qualifiers:
                                    host_name = qualifiers["host"][0]
                                elif "lab_host" in qualifiers:
                                    host_name = qualifiers["lab_host"][0]
                                
                                if "country" in qualifiers:
                                    country = qualifiers["country"][0]
                                if "country" in qualifiers or "lat_lon" in qualifiers:
                                    loc_parts = []
                                    if "country" in qualifiers:
                                        loc_parts.append(qualifiers["country"][0])
                                    if "lat_lon" in qualifiers:
                                        loc_parts.append(qualifiers["lat_lon"][0])
                                    geo_loc = ", ".join(loc_parts)
                                    
                        host_taxid = None
                        if host_name:
                            parts = host_name.split()
                            if len(parts) >= 1:
                                host_genus = parts[0]
                            if len(parts) >= 2:
                                host_species = parts[1]
                            if "strain" in host_name.lower():
                                idx = host_name.lower().find("strain")
                                host_strain = host_name[idx + 6:].strip().strip(":")
                            elif len(parts) >= 3:
                                host_strain = " ".join(parts[2:])
                                
                            host_taxid = resolver.resolve_host_taxid_sync(host_name)
                            
                        desc_lower = record.description.lower() if record.description else ""
                        lifestyle = "UNKNOWN"
                        if any(w in desc_lower for w in ["temperate", "lysogenic", "prophage"]):
                            lifestyle = "TEMPERATE"
                        elif any(w in desc_lower for w in ["lytic", "virulent"]):
                            lifestyle = "LYTIC"
                        elif "chronic" in desc_lower:
                            lifestyle = "CHRONIC"
                            
                        doi = None
                        for ref in record.annotations.get("references", []):
                            if ref.journal and "doi:" in ref.journal.lower():
                                idx = ref.journal.lower().find("doi:")
                                doi = ref.journal[idx + 4:].strip()
                                break
                            
                        raw_attrs = {
                            "organism": record.annotations.get("organism"),
                            "source": record.annotations.get("source"),
                            "date": record.annotations.get("date"),
                            "topology": record.annotations.get("topology"),
                            "keywords": record.annotations.get("keywords")
                        }
                        raw_attrs = {k: v for k, v in raw_attrs.items() if v is not None}
                        
                        val_dict = {
                            "phage_name": phage_name,
                            "ncbi_accession": acc.replace("_", ""),
                            "ncbi_taxid": phage_taxid,
                            "lifestyle": lifestyle,
                            "genome_length": len(record.seq),
                            "gc_content": gc_val,
                            "isolation_host_taxid": host_taxid,
                            "host_genus": host_genus or None,
                            "host_species": host_species or None,
                            "host_strain": host_strain or None,
                            "source_db_name": "BV-BRC",
                            "source_internal_id": acc,
                            "geographic_location": geo_loc,
                            "isolation_country": country,
                            "publication_doi": doi,
                            "raw_attributes": raw_attrs
                        }
                        
                        validated_record = NormalizedPhageRecord(**val_dict)
                        record_dict = validated_record.model_dump()
                        # Serialize raw_attributes to JSON string for Parquet compatibility
                        record_dict["raw_attributes"] = json.dumps(record_dict["raw_attributes"])
                        validated_records.append(record_dict)
                        
                    except Exception as record_ex:
                        errors_list = []
                        if hasattr(record_ex, "errors"):
                            errors_list = record_ex.errors()
                        else:
                            errors_list = [{"msg": str(record_ex), "type": "value_error"}]
                        
                        QuarantineEngine.quarantine_record(
                            source_db_name="BV-BRC",
                            raw_data={"record_id": getattr(record, "id", "unknown"), "description": getattr(record, "description", "")},
                            errors=errors_list,
                            context={"file": str(gb_file.name)},
                            quarantine_dir=quarantine_dir
                        )
            except Exception as file_ex:
                logger.error(f"Failed to parse GenBank file {gb_file.name} for BV-BRC: {file_ex}")
                QuarantineEngine.quarantine_record(
                    source_db_name="BV-BRC",
                    raw_data={"file_name": gb_file.name},
                    errors=[{"msg": str(file_ex), "type": "file_parse_error"}],
                    context={"file": str(gb_file.name)},
                    quarantine_dir=quarantine_dir
                )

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
            df.write_parquet(output_path)
            logger.info(f"BV-BRC transformation complete. Saved {len(validated_records)} validated records to {output_path}")
        else:
            logger.warning("No records successfully validated for BV-BRC.")
            df = pl.DataFrame([], schema=schema)
            df.write_parquet(output_path)
            
        return output_path
