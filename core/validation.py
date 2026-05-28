import json
import logging
from datetime import datetime
from pathlib import Path
from typing import Literal, Optional, Dict, Any, List
from pydantic import BaseModel, Field, field_validator

logger = logging.getLogger("upd_aggregator")

class NormalizedPhageRecord(BaseModel):
    phage_name: str = Field(..., min_length=1)
    ncbi_accession: str = Field(..., pattern=r'^[A-Z]{1,2}\d{5,6}(\.\d)?$|^[A-Z]{4}\d{8,9}(\.\d)?$')
    ncbi_taxid: Optional[int] = Field(None, ge=1)
    lifestyle: Literal['LYTIC', 'TEMPERATE', 'CHRONIC', 'UNKNOWN'] = 'UNKNOWN'
    genome_length: int = Field(..., gt=0)
    gc_content: float = Field(..., ge=0.0, le=100.0)
    
    # Extended fields to support relational mapping
    isolation_host_taxid: Optional[int] = Field(None, ge=1)
    host_genus: Optional[str] = Field(None, max_length=100)
    host_species: Optional[str] = Field(None, max_length=100)
    host_strain: Optional[str] = Field(None, max_length=150)
    
    # Decoupled cross-referencing
    source_db_name: str = Field(..., min_length=1)
    source_internal_id: str = Field(..., min_length=1)
    
    # Extensible metadata
    geographic_location: Optional[str] = Field(None, max_length=255)
    isolation_country: Optional[str] = Field(None, max_length=100)
    publication_doi: Optional[str] = Field(None, max_length=100)
    raw_attributes: Dict[str, Any] = Field(default_factory=dict)

    @field_validator('lifestyle', mode='before')
    @classmethod
    def normalize_lifestyle(cls, v: Any) -> str:
        if v is None:
            return 'UNKNOWN'
        if isinstance(v, bool):
            return 'TEMPERATE' if v else 'LYTIC'
        mapping = {
            'virulent': 'LYTIC', 'lytic': 'LYTIC',
            'temperate': 'TEMPERATE', 'lysogenic': 'TEMPERATE', 'prophage': 'TEMPERATE',
            'chronic': 'CHRONIC'
        }
        return mapping.get(str(v).lower().strip(), 'UNKNOWN')


class QuarantineEngine:
    @staticmethod
    def quarantine_record(source_db_name: str, raw_data: Dict[str, Any], errors: List[Dict[str, Any]], context: Dict[str, Any], quarantine_dir: Path) -> None:
        """Writes a validation-failed record block to a JSON array file under quarantine_dir."""
        quarantine_dir.mkdir(parents=True, exist_ok=True)
        file_path = quarantine_dir / f"{source_db_name.lower()}_corrupt.json"
        
        quarantine_entry = {
            "timestamp": datetime.utcnow().isoformat(),
            "raw_data": raw_data,
            "errors": errors,
            "context": context
        }
        
        existing_data = []
        if file_path.exists() and file_path.stat().st_size > 0:
            try:
                with open(file_path, "r", encoding="utf-8") as f:
                    existing_data = json.load(f)
                    if not isinstance(existing_data, list):
                        existing_data = []
            except Exception as e:
                logger.error(f"Failed to read existing quarantine file {file_path}: {e}. Overwriting.")
                existing_data = []
                
        existing_data.append(quarantine_entry)
        
        try:
            with open(file_path, "w", encoding="utf-8") as f:
                json.dump(existing_data, f, indent=2, default=str)
            logger.warning(f"Record quarantined for source {source_db_name}. Details written to {file_path}")
        except Exception as e:
            logger.error(f"Failed to write quarantine entry for source {source_db_name} to {file_path}: {e}")
