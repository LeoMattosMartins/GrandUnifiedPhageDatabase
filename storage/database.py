import logging
from pathlib import Path
from typing import Dict, Any, List
import polars as pl
from sqlalchemy import create_engine, text
from sqlalchemy.orm import sessionmaker, Session
from storage.models import Base, Host, Phage, PhageXRef, PhageMetadata

logger = logging.getLogger("upd_aggregator")

class DatabaseManager:
    def __init__(self, database_url: str):
        self.database_url = database_url
        self.engine = create_engine(
            database_url,
            pool_pre_ping=True,
            pool_recycle=3600
        )
        self.SessionLocal = sessionmaker(
            autocommit=False,
            autoflush=False,
            bind=self.engine
        )

    def init_db(self) -> None:
        """Creates tables, extensions, and custom types if they do not exist."""
        logger.info("Initializing database schema...")
        
        # Check if database is PostgreSQL to execute raw extension/enum scripts
        if "postgresql" in self.engine.dialect.name:
            try:
                with self.engine.connect() as conn:
                    logger.info("Setting up pg_trgm extension...")
                    conn.execute(text("CREATE EXTENSION IF NOT EXISTS pg_trgm;"))
                    conn.commit()
            except Exception as e:
                logger.warning(f"Failed to create pg_trgm extension: {e}. If you don't have superuser rights, ignore this.")
                
            try:
                # SQLAlchemy's create_all will create the enum type, but we can also pre-create it if needed.
                # Usually create_all handles it. Let's let create_all handle it.
                pass
            except Exception as e:
                logger.warning(f"Failed to check/create phage_lifestyle enum: {e}")

        # Create all tables defined in models.py
        Base.metadata.create_all(bind=self.engine)
        logger.info("Database schema initialized successfully.")

    def load_parquet_to_db(self, parquet_path: Path) -> int:
        """
        Reads a Parquet file and performs transactional upserts into the database.
        If any row fails, the entire block is rolled back cleanly.
        """
        if getattr(self, "use_cli_fallback", False):
            return self.load_parquet_via_cli(parquet_path)

        logger.info(f"Loading Parquet data from {parquet_path} into database...")
        if not parquet_path.exists():
            logger.error(f"Parquet file {parquet_path} does not exist. Skipping database load.")
            return 0

        # Read parquet data using Polars
        df = pl.read_parquet(parquet_path)
        records = df.to_dicts()
        total_records = len(records)
        
        logger.info(f"Loaded {total_records} records from Parquet. Initiating atomic transactional upload...")
        
        session = self.SessionLocal()
        inserted_or_updated = 0
        
        try:
            # Wrap everything in a single transaction block
            from tqdm import tqdm
            with session.begin():
                for idx, row in enumerate(tqdm(records, desc="Loading database records"), start=1):
                    # 1. Upsert Host if host_taxid is present
                    host_taxid = row.get("isolation_host_taxid")
                    if host_taxid is not None:
                        host = session.query(Host).filter_by(host_taxid=host_taxid).first()
                        genus = row.get("host_genus") or "Unknown"
                        species = row.get("host_species") or "Unknown"
                        strain = row.get("host_strain")
                        
                        if not host:
                            host = Host(
                                host_taxid=host_taxid,
                                genus=genus,
                                species=species,
                                strain=strain
                            )
                            session.add(host)
                        else:
                            host.genus = genus
                            host.species = species
                            host.strain = strain

                    # 2. Upsert Phage by unique ncbi_accession
                    accession = row.get("ncbi_accession")
                    if not accession:
                        raise ValueError(f"Record at row {idx} is missing ncbi_accession")
                        
                    phage = session.query(Phage).filter_by(ncbi_accession=accession).first()
                    
                    phage_name = row.get("phage_name") or "Unknown Phage"
                    ncbi_taxid = row.get("ncbi_taxid")
                    lifestyle = row.get("lifestyle") or "UNKNOWN"
                    genome_length = row.get("genome_length")
                    gc_content = row.get("gc_content")
                    
                    if not phage:
                        phage = Phage(
                            phage_name=phage_name,
                            ncbi_accession=accession,
                            ncbi_taxid=ncbi_taxid,
                            lifestyle=lifestyle,
                            genome_length=genome_length,
                            gc_content=gc_content,
                            isolation_host_taxid=host_taxid
                        )
                        session.add(phage)
                        session.flush() # Flush to populate upd_id
                    else:
                        phage.phage_name = phage_name
                        phage.ncbi_taxid = ncbi_taxid
                        phage.lifestyle = lifestyle
                        phage.genome_length = genome_length
                        phage.gc_content = gc_content
                        phage.isolation_host_taxid = host_taxid
                        session.flush()

                    # 3. Upsert PhageXRef by upd_id and source_db_name
                    source_db = row.get("source_db_name") or "UNKNOWN"
                    source_id = row.get("source_internal_id") or accession
                    
                    xref = session.query(PhageXRef).filter_by(
                        upd_id=phage.upd_id,
                        source_db_name=source_db
                    ).first()
                    
                    if not xref:
                        xref = PhageXRef(
                            upd_id=phage.upd_id,
                            source_db_name=source_db,
                            source_internal_id=source_id
                        )
                        session.add(xref)
                    else:
                        xref.source_internal_id = source_id

                    geo_loc = row.get("geographic_location")
                    iso_country = row.get("isolation_country")
                    doi = row.get("publication_doi")
                    import json
                    raw_attrs = row.get("raw_attributes")
                    if isinstance(raw_attrs, str):
                        try:
                            raw_attrs = json.loads(raw_attrs)
                        except Exception:
                            raw_attrs = {}
                    if not raw_attrs:
                        raw_attrs = {}
                    
                    metadata = session.query(PhageMetadata).filter_by(upd_id=phage.upd_id).first()
                    
                    if not metadata:
                        metadata = PhageMetadata(
                            upd_id=phage.upd_id,
                            geographic_location=geo_loc,
                            isolation_country=iso_country,
                            publication_doi=doi,
                            raw_attributes=raw_attrs
                        )
                        session.add(metadata)
                    else:
                        metadata.geographic_location = geo_loc
                        metadata.isolation_country = iso_country
                        metadata.publication_doi = doi
                        metadata.raw_attributes = raw_attrs

                    inserted_or_updated += 1
                    
            logger.info(f"Successfully committed all {inserted_or_updated}/{total_records} records.")
            return inserted_or_updated
            
        except Exception as e:
            logger.error(f"Transaction failed and was rolled back. Error encountered: {e}")
            session.rollback()
            raise e
        finally:
            session.close()

    def load_parquet_via_cli(self, parquet_path: Path) -> int:
        """
        Loads parquet data into Supabase by generating a batch SQL insert/upsert file
        and running it via 'supabase db query --linked -f <temp_sql>'.
        """
        logger.info(f"Loading Parquet data from {parquet_path} into Supabase via CLI...")
        if not parquet_path.exists():
            logger.error(f"Parquet file {parquet_path} does not exist. Skipping database load.")
            return 0

        df = pl.read_parquet(parquet_path)
        records = df.to_dicts()
        total_records = len(records)
        if total_records == 0:
            return 0

        logger.info(f"Loaded {total_records} records from Parquet. Building SQL batch...")

        sql_lines = []
        sql_lines.append("BEGIN;")
        
        def pg_escape(val):
            if val is None:
                return "NULL"
            if isinstance(val, bool):
                return "TRUE" if val else "FALSE"
            if isinstance(val, (int, float)):
                return str(val)
            escaped = str(val).replace("'", "''")
            return f"'{escaped}'"

        import json

        from tqdm import tqdm
        for idx, row in enumerate(tqdm(records, desc="Compiling database upload statements"), start=1):
            # 1. Host upsert
            host_taxid = row.get("isolation_host_taxid")
            if host_taxid is not None:
                genus = row.get("host_genus") or "Unknown"
                species = row.get("host_species") or "Unknown"
                strain = row.get("host_strain")
                
                sql_lines.append(f"""
INSERT INTO hosts (host_taxid, genus, species, strain, updated_at)
VALUES ({int(host_taxid)}, {pg_escape(genus)}, {pg_escape(species)}, {pg_escape(strain)}, now())
ON CONFLICT (host_taxid) DO UPDATE SET
  genus = EXCLUDED.genus,
  species = EXCLUDED.species,
  strain = EXCLUDED.strain,
  updated_at = now();
""")

            # 2. Phage upsert
            accession = row.get("ncbi_accession")
            if not accession:
                logger.error(f"Record at row {idx} is missing ncbi_accession")
                continue
                
            phage_name = row.get("phage_name") or "Unknown Phage"
            ncbi_taxid = row.get("ncbi_taxid")
            ncbi_taxid_val = int(ncbi_taxid) if ncbi_taxid is not None else "NULL"
            lifestyle = row.get("lifestyle") or "UNKNOWN"
            genome_length = row.get("genome_length")
            gc_content = row.get("gc_content")
            host_taxid_val = int(host_taxid) if host_taxid is not None else "NULL"

            sql_lines.append(f"""
INSERT INTO phages (phage_name, ncbi_accession, ncbi_taxid, lifestyle, genome_length, gc_content, isolation_host_taxid)
VALUES ({pg_escape(phage_name)}, {pg_escape(accession)}, {ncbi_taxid_val}, {pg_escape(lifestyle)}, {int(genome_length)}, {float(gc_content)}, {host_taxid_val})
ON CONFLICT (ncbi_accession) DO UPDATE SET
  phage_name = EXCLUDED.phage_name,
  ncbi_taxid = EXCLUDED.ncbi_taxid,
  lifestyle = EXCLUDED.lifestyle,
  genome_length = EXCLUDED.genome_length,
  gc_content = EXCLUDED.gc_content,
  isolation_host_taxid = EXCLUDED.isolation_host_taxid;
""")

            # 3. PhageXRef upsert
            source_db = row.get("source_db_name") or "UNKNOWN"
            source_id = row.get("source_internal_id") or accession

            sql_lines.append(f"""
INSERT INTO phage_xrefs (upd_id, source_db_name, source_internal_id)
SELECT (SELECT upd_id FROM phages WHERE ncbi_accession = {pg_escape(accession)}), {pg_escape(source_db)}, {pg_escape(source_id)}
WHERE NOT EXISTS (
  SELECT 1 FROM phage_xrefs 
  WHERE upd_id = (SELECT upd_id FROM phages WHERE ncbi_accession = {pg_escape(accession)})
    AND source_db_name = {pg_escape(source_db)}
);
""")

            # 4. PhageMetadata upsert
            geo_loc = row.get("geographic_location")
            iso_country = row.get("isolation_country")
            doi = row.get("publication_doi")
            raw_attrs = row.get("raw_attributes")
            if isinstance(raw_attrs, str):
                try:
                    raw_attrs = json.loads(raw_attrs)
                except Exception:
                    raw_attrs = {}
            if not raw_attrs:
                raw_attrs = {}
            raw_attrs_json = json.dumps(raw_attrs)

            sql_lines.append(f"""
INSERT INTO phage_metadata (upd_id, geographic_location, isolation_country, publication_doi, raw_attributes)
VALUES (
  (SELECT upd_id FROM phages WHERE ncbi_accession = {pg_escape(accession)}),
  {pg_escape(geo_loc)},
  {pg_escape(iso_country)},
  {pg_escape(doi)},
  {pg_escape(raw_attrs_json)}::jsonb
)
ON CONFLICT (upd_id) DO UPDATE SET
  geographic_location = EXCLUDED.geographic_location,
  isolation_country = EXCLUDED.isolation_country,
  publication_doi = EXCLUDED.publication_doi,
  raw_attributes = EXCLUDED.raw_attributes;
""")

        sql_lines.append("COMMIT;")

        # Write to temporary file
        import tempfile
        import subprocess
        
        with tempfile.NamedTemporaryFile(mode="w", suffix=".sql", delete=False) as temp_sql:
            temp_sql.write("\n".join(sql_lines))
            temp_sql_path = Path(temp_sql.name)

        try:
            logger.info(f"Executing generated SQL batch ({temp_sql_path}) via Supabase CLI...")
            # Run the CLI
            res = subprocess.run(
                ["supabase", "db", "query", "--linked", "-f", str(temp_sql_path)],
                capture_output=True,
                text=True,
                check=True
            )
            logger.info("Supabase CLI transaction completed successfully.")
            return total_records
        except subprocess.CalledProcessError as err:
            logger.error(f"Supabase CLI load failed. Error code {err.returncode}. Output:\n{err.stderr or err.stdout}")
            raise RuntimeError(f"CLI upload failure: {err.stderr or err.stdout}")
        finally:
            # Clean up temp file
            if temp_sql_path.exists():
                temp_sql_path.unlink()
