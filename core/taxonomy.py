import sqlite3
import logging
from pathlib import Path
from typing import Optional
import httpx
from core.base import resilient_async_call

logger = logging.getLogger("upd_aggregator")

class NCBITaxonomyResolver:
    def __init__(self, cache_db_path: Path):
        self.cache_db_path = cache_db_path
        self._init_db()
        self.memory_cache = {}

    def _init_db(self) -> None:
        self.cache_db_path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(self.cache_db_path)
        try:
            with conn:
                conn.execute("""
                    CREATE TABLE IF NOT EXISTS taxonomy_cache (
                        host_name TEXT PRIMARY KEY,
                        tax_id INTEGER NOT NULL
                    )
                """)
        finally:
            conn.close()

    def get_cached_taxid(self, host_name: str) -> Optional[int]:
        host_name_clean = host_name.strip()
        if host_name_clean in self.memory_cache:
            val = self.memory_cache[host_name_clean]
            return None if val == -1 else val

        conn = sqlite3.connect(self.cache_db_path)
        try:
            cursor = conn.cursor()
            cursor.execute("SELECT tax_id FROM taxonomy_cache WHERE host_name = ?", (host_name_clean,))
            row = cursor.fetchone()
            if row:
                val = row[0]
                self.memory_cache[host_name_clean] = val
                return None if val == -1 else val
        except Exception as e:
            logger.error(f"Error querying SQLite taxonomy cache for '{host_name_clean}': {e}")
        finally:
            conn.close()
        return None

    def cache_taxid(self, host_name: str, tax_id: Optional[int]) -> None:
        host_name_clean = host_name.strip()
        val = tax_id if tax_id is not None else -1
        self.memory_cache[host_name_clean] = val
        conn = sqlite3.connect(self.cache_db_path)
        try:
            with conn:
                conn.execute("INSERT OR REPLACE INTO taxonomy_cache (host_name, tax_id) VALUES (?, ?)", (host_name_clean, val))
        except Exception as e:
            logger.error(f"Error saving to SQLite taxonomy cache for '{host_name_clean}': {e}")
        finally:
            conn.close()

    async def resolve_host_taxid(self, host_name: str) -> Optional[int]:
        if not host_name or not host_name.strip():
            return None
        
        host_name_clean = host_name.strip()
        
        # 1. Check local cache (memory / SQLite)
        self.get_cached_taxid(host_name_clean)
        if host_name_clean in self.memory_cache:
            val = self.memory_cache[host_name_clean]
            return None if val == -1 else val

        # 2. Call NCBI Taxonomy API asynchronously
        async def _fetch_from_ncbi() -> Optional[int]:
            url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            params = {
                "db": "taxonomy",
                "term": host_name_clean,
                "retmode": "json"
            }
            async with httpx.AsyncClient(timeout=10.0) as client:
                response = await client.get(url, params=params)
                response.raise_for_status()
                data = response.json()
                id_list = data.get("esearchresult", {}).get("idlist", [])
                if id_list:
                    return int(id_list[0])
                return None

        try:
            tax_id = await resilient_async_call(_fetch_from_ncbi)
            self.cache_taxid(host_name_clean, tax_id)
            return tax_id
        except Exception as e:
            logger.error(f"Failed to resolve Host TaxID for name '{host_name_clean}' via NCBI: {e}")

        return None

    def resolve_host_taxid_sync(self, host_name: str) -> Optional[int]:
        """Synchronously resolves host tax id, running the async resolver in a new thread if needed."""
        if not host_name or not host_name.strip():
            return None
            
        host_name_clean = host_name.strip()
        self.get_cached_taxid(host_name_clean)
        if host_name_clean in self.memory_cache:
            val = self.memory_cache[host_name_clean]
            return None if val == -1 else val
            
        import threading
        import asyncio
        
        result = None
        exception = None
        
        def target():
            nonlocal result, exception
            loop = asyncio.new_event_loop()
            asyncio.set_event_loop(loop)
            try:
                result = loop.run_until_complete(self.resolve_host_taxid(host_name_clean))
            except Exception as e:
                exception = e
            finally:
                loop.close()
                
        thread = threading.Thread(target=target)
        thread.start()
        thread.join()
        
        if exception:
            logger.error(f"Error resolving host taxonomy in thread: {exception}")
            
        return result
