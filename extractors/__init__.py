from typing import Dict, Type, Optional
from core.base import BasePhageExtractor
from extractors.phagesdb import PhagesDBExtractor
from extractors.inphared import InpharedExtractor
from extractors.bvbrc import BVBRCExtractor
from core.taxonomy import NCBITaxonomyResolver

EXTRACTOR_REGISTRY: Dict[str, Type[BasePhageExtractor]] = {
    "phagesdb": PhagesDBExtractor,
    "inphared": InpharedExtractor,
    "bvbrc": BVBRCExtractor
}

def get_extractor(name: str, limit: Optional[int] = None, taxonomy_resolver: Optional[NCBITaxonomyResolver] = None, max_workers: int = 4) -> BasePhageExtractor:
    name_clean = name.strip().lower()
    if name_clean not in EXTRACTOR_REGISTRY:
        raise ValueError(f"Unknown extractor: {name}. Available: {list(EXTRACTOR_REGISTRY.keys())}")
    
    klass = EXTRACTOR_REGISTRY[name_clean]
    if name_clean in ["inphared", "bvbrc"]:
        return klass(limit=limit, taxonomy_resolver=taxonomy_resolver, max_workers=max_workers)
    return klass(limit=limit, taxonomy_resolver=taxonomy_resolver)
