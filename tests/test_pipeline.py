import json
import unittest
from datetime import datetime
from pathlib import Path
import tempfile
import shutil

from pydantic import ValidationError
from core.validation import NormalizedPhageRecord, QuarantineEngine
from core.taxonomy import NCBITaxonomyResolver
from storage.database import DatabaseManager
from storage.models import Base, Host, Phage

class TestPipeline(unittest.TestCase):
    def setUp(self):
        # Create a temp directory for staging
        self.test_dir = Path(tempfile.mkdtemp())
        self.quarantine_dir = self.test_dir / "quarantine"
        self.cache_db_path = self.test_dir / "taxonomy_cache.sqlite"
        self.sqlite_db_path = self.test_dir / "phage_database.sqlite"

    def tearDown(self):
        # Clean up temp files
        shutil.rmtree(self.test_dir)

    def test_pydantic_validation(self):
        """Verify Pydantic validation matches constraints and normalizes lifestyles."""
        # 1. Valid record
        valid_data = {
            "phage_name": "Lambda",
            "ncbi_accession": "NC001416.1",
            "ncbi_taxid": 10699,
            "lifestyle": "temperate",  # Should normalize to TEMPERATE
            "genome_length": 48502,
            "gc_content": 49.85,
            "source_db_name": "INPHARED",
            "source_internal_id": "NC001416"
        }
        record = NormalizedPhageRecord(**valid_data)
        self.assertEqual(record.lifestyle, "TEMPERATE")
        self.assertEqual(record.ncbi_accession, "NC001416.1")

        # 2. Invalid accession pattern
        invalid_data = valid_data.copy()
        invalid_data["ncbi_accession"] = "INVALID_ACCESSION"
        with self.assertRaises(ValidationError):
            NormalizedPhageRecord(**invalid_data)

        # 3. Invalid gc_content (le 100)
        invalid_data2 = valid_data.copy()
        invalid_data2["gc_content"] = 150.0
        with self.assertRaises(ValidationError):
            NormalizedPhageRecord(**invalid_data2)

    def test_quarantine_engine(self):
        """Verify the quarantine engine isolates corrupt records correctly."""
        raw_data = {"phage_name": "CorruptPhage", "ncbi_accession": "BAD"}
        errors = [{"loc": ["ncbi_accession"], "msg": "Pattern mismatch", "type": "value_error"}]
        context = {"file": "test.json"}

        QuarantineEngine.quarantine_record(
            source_db_name="TestDB",
            raw_data=raw_data,
            errors=errors,
            context=context,
            quarantine_dir=self.quarantine_dir
        )

        quarantine_file = self.quarantine_dir / "testdb_corrupt.json"
        self.assertTrue(quarantine_file.exists())

        with open(quarantine_file, "r") as f:
            data = json.load(f)
            self.assertEqual(len(data), 1)
            self.assertEqual(data[0]["raw_data"]["phage_name"], "CorruptPhage")
            self.assertEqual(data[0]["errors"][0]["msg"], "Pattern mismatch")

    def test_taxonomy_cache(self):
        """Verify local taxonomy cache stores and returns data."""
        resolver = NCBITaxonomyResolver(self.cache_db_path)
        
        # Initially not cached
        cached = resolver.get_cached_taxid("Escherichia coli")
        self.assertIsNone(cached)

        # Cache a mock tax_id
        resolver.cache_taxid("Escherichia coli", 562)
        
        # Verify cache lookup works
        cached2 = resolver.get_cached_taxid("Escherichia coli")
        self.assertEqual(cached2, 562)

    def test_atomic_rollback(self):
        """Verify database upsert rollbacks cleanly when a constraints failure occurs."""
        db_url = f"sqlite:///{self.sqlite_db_path}"
        db_manager = DatabaseManager(db_url)
        db_manager.init_db()

        # Write clean data parquet
        import polars as pl
        parquet_path = self.test_dir / "test.parquet"
        
        records = [
            {
                "phage_name": "Phage1",
                "ncbi_accession": "NC001416",
                "ncbi_taxid": 10699,
                "lifestyle": "TEMPERATE",
                "genome_length": 48502,
                "gc_content": 49.85,
                "isolation_host_taxid": 562,
                "host_genus": "Escherichia",
                "host_species": "coli",
                "host_strain": "K-12",
                "source_db_name": "INPHARED",
                "source_internal_id": "NC001416",
                "geographic_location": "USA",
                "isolation_country": "USA",
                "publication_doi": "10.1000/xyz123",
                "raw_attributes": '{"source": "test"}'
            },
            # Second record has constraint violation: genome_length must be > 0
            {
                "phage_name": "Phage2",
                "ncbi_accession": "NC001422",
                "ncbi_taxid": 10699,
                "lifestyle": "LYTIC",
                "genome_length": -100,  # Fails CheckConstraint('genome_length > 0')
                "gc_content": 50.0,
                "isolation_host_taxid": 562,
                "host_genus": "Escherichia",
                "host_species": "coli",
                "host_strain": "K-12",
                "source_db_name": "INPHARED",
                "source_internal_id": "NC001422",
                "geographic_location": "USA",
                "isolation_country": "USA",
                "publication_doi": "10.1000/xyz124",
                "raw_attributes": '{"source": "test"}'
            }
        ]

        df = pl.DataFrame(records)
        df.write_parquet(parquet_path)

        # Ingesting should fail and roll back the first record too
        with self.assertRaises(Exception):
            db_manager.load_parquet_to_db(parquet_path)

        # Check that Phage1 was NOT inserted (rolled back cleanly)
        session = db_manager.SessionLocal()
        phages_count = session.query(Phage).count()
        session.close()

        self.assertEqual(phages_count, 0, "Database was not rolled back cleanly; records were partially committed.")

if __name__ == "__main__":
    unittest.main()
