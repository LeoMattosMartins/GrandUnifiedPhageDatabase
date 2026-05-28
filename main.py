import asyncio
import json
import logging
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Optional

import click
from dotenv import load_dotenv

from core.taxonomy import NCBITaxonomyResolver
from extractors import get_extractor
from storage.database import DatabaseManager

# Load environment variables from .env file
load_dotenv()

# Structured JSON Logger Setup
class JSONFormatter(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        log_record = {
            "timestamp": self.formatTime(record, "%Y-%m-%dT%H:%M:%S"),
            "level": record.levelname,
            "logger": record.name,
            "message": record.getMessage(),
        }
        if record.exc_info:
            log_record["exception"] = self.formatException(record.exc_info)
        return json.dumps(log_record)

logger = logging.getLogger("upd_aggregator")

# File handler for detailed INFO logs
file_handler = logging.FileHandler("pipeline.log", encoding="utf-8")
file_handler.setFormatter(JSONFormatter())
file_handler.setLevel(logging.INFO)
logger.addHandler(file_handler)

# Console handler for ERROR logs (to avoid clashing with tqdm progress bars)
console_handler = logging.StreamHandler(sys.stderr)
console_handler.setFormatter(JSONFormatter())
console_handler.setLevel(logging.ERROR)
logger.addHandler(console_handler)

logger.setLevel(logging.INFO)
# Prevent propagation to default root logger to avoid duplicate stdout outputs
logger.propagate = False

@click.command()
@click.option(
    "--sync-source",
    type=click.Choice(["phagesdb", "inphared", "bvbrc", "all"]),
    required=True,
    help="Target biological database source to ingest.",
)
@click.option(
    "--limit",
    type=int,
    default=None,
    help="Cap the number of records to fetch and process.",
)
@click.option(
    "--max-workers",
    type=int,
    default=4,
    help="Maximum workers for ThreadPoolExecutor downloads.",
)
@click.option(
    "--db-url",
    type=str,
    default=None,
    help="Explicit database URL (overrides DATABASE_URL env var).",
)
def main(sync_source: str, limit: Optional[int], max_workers: int, db_url: Optional[str]) -> None:
    """Unified Phage Database (UPD) Aggregator Engine CLI."""
    logger.info("Initializing UPD Aggregator Engine...")
    
    # 1. Scaffolding directories
    workspace_dir = Path(__file__).resolve().parent
    data_dir = workspace_dir / "data"
    raw_dir = data_dir / "raw"
    processed_dir = data_dir / "processed"
    quarantine_dir = data_dir / "quarantine"
    
    raw_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)
    quarantine_dir.mkdir(parents=True, exist_ok=True)
    
    # 2. Taxonomy Cache setup
    taxonomy_db = data_dir / "taxonomy_cache.sqlite"
    taxonomy_resolver = NCBITaxonomyResolver(cache_db_path=taxonomy_db)
    
    # 3. Database URL selection & fallback
    resolved_db_url = db_url or os.getenv("DATABASE_URL")
    fallback_used = False
    
    if not resolved_db_url:
        sqlite_db = data_dir / "phage_database.sqlite"
        resolved_db_url = f"sqlite:///{sqlite_db}"
        fallback_used = True
        logger.warning(
            f"No database URL provided in options or environment. "
            f"Falling back to local SQLite database at: {sqlite_db}"
        )
        
    # Attempt connecting and initializing
    try:
        db_manager = DatabaseManager(resolved_db_url)
        db_manager.init_db()
        db_manager.use_cli_fallback = False
    except Exception as e:
        # Check if Supabase CLI can connect
        logger.warning(f"Failed to connect via SQLAlchemy: {e}. Attempting Supabase CLI fallback...")
        import subprocess
        try:
            res = subprocess.run(["supabase", "db", "query", "--linked", "SELECT 1"], capture_output=True, text=True, check=True)
            logger.info("Successfully connected to Supabase using the CLI.")
            
            # Let's initialize schema via CLI using our schema.sql
            schema_file = workspace_dir / "schema.sql"
            if schema_file.exists():
                logger.info("Initializing schema via CLI...")
                subprocess.run(["supabase", "db", "query", "--linked", "-f", str(schema_file)], check=True)
                logger.info("Schema initialized successfully via CLI.")
            
            db_manager = DatabaseManager(resolved_db_url)
            db_manager.use_cli_fallback = True
        except Exception as cli_err:
            logger.error(f"Supabase CLI fallback also failed: {cli_err}")
            if not fallback_used:
                # If target database fails, try falling back to SQLite to ensure pipeline completion
                sqlite_db = data_dir / "phage_database.sqlite"
                resolved_db_url = f"sqlite:///{sqlite_db}"
                logger.warning(
                    f"Failed to connect to primary database. Falling back to local SQLite at {sqlite_db}. "
                    f"SQLAlchemy error: {e}, CLI error: {cli_err}"
                )
                db_manager = DatabaseManager(resolved_db_url)
                db_manager.init_db()
                db_manager.use_cli_fallback = False
            else:
                logger.error(f"Failed to initialize even fallback database: {cli_err}")
                sys.exit(1)

    # 4. Ingestion Orchestration
    sources = ["phagesdb", "inphared", "bvbrc"] if sync_source == "all" else [sync_source]
    
    async def run_pipeline():
        for source in sources:
            logger.info(f"--- Starting ETL stage for source: {source.upper()} ---")
            
            try:
                # Factory pattern extractor instantiation
                extractor = get_extractor(
                    name=source,
                    limit=limit,
                    taxonomy_resolver=taxonomy_resolver,
                    max_workers=max_workers
                )
                
                # Ingestion Phase (Async)
                logger.info(f"[{source.upper()}] Phase 1/3: Fetching raw data...")
                raw_path = await extractor.fetch_raw_data(data_dir)
                logger.info(f"[{source.upper()}] Raw data saved to: {raw_path}")
                
                # Transformation Phase (Sync)
                logger.info(f"[{source.upper()}] Phase 2/3: Transforming data and validating against Pydantic model...")
                output_parquet = processed_dir / f"{source}.parquet"
                extractor.transform_to_parquet(raw_path=raw_path, output_path=output_parquet)
                logger.info(f"[{source.upper()}] Staged Parquet file written: {output_parquet}")
                
                # Load Phase (Sync)
                logger.info(f"[{source.upper()}] Phase 3/3: Committing transactional upsert to target database...")
                rows_upserted = db_manager.load_parquet_to_db(parquet_path=output_parquet)
                logger.info(f"[{source.upper()}] Stage completed. Records upserted: {rows_upserted}")
                
            except Exception as pipeline_err:
                logger.exception(f"Pipeline failed for source {source}: {pipeline_err}")
                
    # Run the async pipeline loop
    asyncio.run(run_pipeline())
    logger.info("UPD Aggregator Engine execution completed.")

if __name__ == "__main__":
    main()
