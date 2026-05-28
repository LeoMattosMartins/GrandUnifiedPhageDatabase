import asyncio
import time
import logging
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Callable, Any

logger = logging.getLogger("upd_aggregator")

class BasePhageExtractor(ABC):
    """Abstract Base Class establishing the contract for all Phage Data Sources."""
    
    @abstractmethod
    async def fetch_raw_data(self, staging_dir: Path) -> Path:
        """Asynchronously downloads source data (GenBank/TSV/Tarball) to local storage."""
        pass

    @abstractmethod
    def transform_to_parquet(self, raw_path: Path, output_path: Path) -> Path:
        """Parses raw files into intermediate strongly typed Parquet tables."""
        pass


async def resilient_async_call(func: Callable[..., Any], *args: Any, max_attempts: int = 4, base_backoff: float = 1.5, **kwargs: Any) -> Any:
    """
    Executes an async call with exponential backoff retry strategy.
    Backoff time: 2^attempt * base_backoff seconds.
    Caps at max_attempts (default 4).
    """
    for attempt in range(1, max_attempts + 1):
        try:
            if asyncio.iscoroutinefunction(func):
                return await func(*args, **kwargs)
            else:
                return func(*args, **kwargs)
        except Exception as e:
            backoff_time = (2 ** attempt) * base_backoff
            logger.warning(
                f"Attempt {attempt}/{max_attempts} failed for {func.__name__ if hasattr(func, '__name__') else str(func)} with error: {e}. "
                f"Retrying in {backoff_time:.2f} seconds..."
            )
            if attempt == max_attempts:
                logger.error(f"Hard failure reached for {func.__name__ if hasattr(func, '__name__') else str(func)} after {max_attempts} attempts.")
                raise e
            await asyncio.sleep(backoff_time)


def resilient_sync_call(func: Callable[..., Any], *args: Any, max_attempts: int = 4, base_backoff: float = 1.5, **kwargs: Any) -> Any:
    """
    Executes a sync call with exponential backoff retry strategy.
    Backoff time: 2^attempt * base_backoff seconds.
    Caps at max_attempts (default 4).
    """
    for attempt in range(1, max_attempts + 1):
        try:
            return func(*args, **kwargs)
        except Exception as e:
            backoff_time = (2 ** attempt) * base_backoff
            logger.warning(
                f"Attempt {attempt}/{max_attempts} failed for {func.__name__ if hasattr(func, '__name__') else str(func)} with error: {e}. "
                f"Retrying in {backoff_time:.2f} seconds..."
            )
            if attempt == max_attempts:
                logger.error(f"Hard failure reached for {func.__name__ if hasattr(func, '__name__') else str(func)} after {max_attempts} attempts.")
                raise e
            time.sleep(backoff_time)
