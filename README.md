# Aggregator Engine Use Case -- The Grand Unified Phage Database

Bayer Co.Lab AIxBio Hackathon 2026

The ** Grand Unified Phage Database (GUPD) ** is an enterprise-grade, asynchronous, event-driven ETL (Extract, Transform, Load) pipeline built in object-oriented Python. The engine aggregates phage genomic data from three major biological sources (**PhagesDB**, **INPHARED**, and **BV-BRC**), validates data integrity against strict schemas, and performs atomic upserts into a relational database.

---

## 1. System Architecture

```
+---------------------------------------------------------------------------------------+
|                                  EXTRACTION LAYER                                     |
|  [INPHARED Extractor]     [PhagesDB Extractor]     [BV-BRC Extractor]   (Multi-Thread)|
+---------------------------------------------------------------------------------------+
                                           |
                                           v  (Raw Compressed Storage)
+---------------------------------------------------------------------------------------+
|                                   STAGING LAYER                                       |
|                    /data/raw/  -->  Validated .parquet Streams                        |
+---------------------------------------------------------------------------------------+
                                           |
                                           v  (Transformation Factory & Pydantic Schema)
+---------------------------------------------------------------------------------------+
|                                TRANSFORM & VAL LAYER                                  |
|            NCBI Taxonomy Resolver  <--->  Biopython GenBank Parsing Engine            |
+---------------------------------------------------------------------------------------+
                                           |
                                           v  (Transactional Upsert & GIN Indexing)
+---------------------------------------------------------------------------------------+
|                                 LOAD & STORAGE LAYER                                  |
|            PostgreSQL / Supabase Engine (Temporal Versioning & JSONB Queries)         |
+---------------------------------------------------------------------------------------+
```

### Key Subsystems
- **Ingestion Factory**: Abstract Base Class (`BasePhageExtractor`) establishing the contract for all sources. Future databases can be added by implementing a subclass.
- **Biopython GenBank Parser**: Stream-reads raw `.gbk` files with `SeqIO.parse` to extract coordinates, host taxonomy cross-references, and coordinates without memory saturation (stays under 2.0 GB RAM limit).
- **NCBI Taxonomy Resolver**: Asynchronously queries NCBI Entrez Taxonomy E-utilities to resolve host scientific names to parent TaxIDs, caching results in a local SQLite database to prevent redundant queries.
- **Integrity Guardrail & Quarantine**: Validates records against a strict Pydantic model (`NormalizedPhageRecord`). Failed records are isolated to `/data/quarantine/<source>_corrupt.json` alongside detailed error reports.
- **Atomic Database Loader**: Connection manager using SQLAlchemy pools to perform bulk transactional upserts. If a single row fails (e.g. constraints check), the entire batch is rolled back to keep the database healthy.

---

## 2. Directory Layout

```
├── core/                  # Factory Interfaces & Core Engine Logic
│   ├── base.py            # BasePhageExtractor and retry client wrappers
│   ├── taxonomy.py        # NCBI Taxonomy Resolver with local SQLite cache
│   └── validation.py      # Pydantic models & Quarantine Engine
├── extractors/            # Subclassed API & FTP Ingestion Engines
│   ├── __init__.py        # Extractor Factory registry
│   ├── phagesdb.py        # PhagesDB Extractor (Async HTTPX + Semaphore)
│   ├── inphared.py        # INPHARED Extractor (ThreadPoolExecutor, parses GBK/TSV)
│   └── bvbrc.py           # BV-BRC Extractor (ThreadPoolExecutor, parses GBK/TSV)
├── storage/               # Connection Pools, DDL execution, and models
│   ├── database.py        # Connection manager, transactions, atomic upserts
│   └── models.py          # SQLAlchemy models matching the SQL DDL
├── data/                  # Local volumes
│   ├── raw/               # Downloaded raw data
│   ├── processed/         # Staged parquet files
│   └── quarantine/        # Quarantined corrupt JSONs
├── tests/                 # Verification suite
│   └── test_pipeline.py   # Unit/integration tests
├── main.py                # Command-Line Interface (CLI) Orchestrator
├── requirements.txt       # Project python dependencies
└── .env                   # Environment secrets and config
```

---

## 3. Setup and Inception

Ensure you have `uv` installed (or your standard virtual environment tools). `uv` is recommended for high-performance dependency management.

### Installation
```bash
# Create a virtual environment and install dependencies
uv venv
uv pip install -r requirements.txt
```

### Configuration (`.env`)
Create a `.env` file in the root directory. Paste your Supabase PostgreSQL connection string:
```ini
DATABASE_URL=postgresql://postgres.[project-ref]:[password]@aws-0-[region].pooler.supabase.com:6543/postgres?sslmode=require
```
> [!NOTE]
> **Database Fallback**: If the database URL is not configured or fails to connect, the engine will automatically fall back to creating and loading a local SQLite database at `data/phage_database.sqlite`.

---

## 4. Execution Commands

The CLI orchestrator provides granular control over syncing phases:

### Run the Test Suite
```bash
uv run python -m unittest tests/test_pipeline.py
```

### Ingest Data
```bash
# Ingest 5 records from PhagesDB (useful for quick connectivity verification)
uv run python main.py --sync-source phagesdb --limit 5

# Ingest INPHARED database
uv run python main.py --sync-source inphared --limit 10

# Ingest BV-BRC database
uv run python main.py --sync-source bvbrc --limit 10

# Run full ETL pipeline on all databases (unlimited)
uv run python main.py --sync-source all --max-workers 8
```

---

## 5. Maintenance and Update Strategy

To keep the database relevant and updated over time, implement the following operational procedures:

### A. Monthly Automated Syncs (Cron Job)
Phage databases undergo regular monthly curation. Setting up a monthly cron job ensures new NCBI accessions and PhagesDB entries are imported automatically.

Open your server's crontab:
```bash
crontab -e
```
Add the following line to execute the engine on the first day of every month at midnight:
```bash
0 0 1 * * cd /path/to/GrandUnifiedPhageDatabase && .venv/bin/python main.py --sync-source all --max-workers 4 >> logs/cron.log 2>&1
```

### B. Monitoring Quarantine Queues
When records fail validation, they are diverted to the `data/quarantine/` folder rather than crashing the pipeline. Maintainers should inspect these files periodically:
1. **Accession Discrepancies**: Accessions failing the strict NCBI pattern (e.g. `^[A-Z]{1,2}\d{5,6}(\.\d)?$`) might be legacy or misformatted identifiers.
2. **Missing Host TaxIDs**: Scientific names that NCBI cannot resolve automatically (resulting in `null` taxid) will appear in quarantine if marked mandatory in schemas, or will have their host mapping skipped. Inspect `/data/quarantine/*_corrupt.json` to resolve host scientific names manually and update the `data/taxonomy_cache.sqlite` cache to prevent future NCBI requests.

### C. Rebuilding the Taxonomy Cache
If host taxonomies change, or to clear invalid mappings, delete the local cache file:
```bash
rm data/taxonomy_cache.sqlite
```
The resolver will automatically re-initialize and fetch fresh standard TaxIDs from NCBI during the next sync.

### D. Managing Temporal Versioning
The database table `phages` uses temporal tracking fields `valid_from` and `valid_to` to represent genome records' system lifespan. When a phage genome sequence is updated at NCBI, the aggregator inserts the new sequence version while setting the old version's `valid_to` timestamp to the current time. This preserves historical genome states for downstream biological reproducibility.
