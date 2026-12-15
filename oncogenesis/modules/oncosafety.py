"""Comparable-assay coverage only; no safety or therapeutic claims."""
from .core import Evidence
from ..evaluation import matched_context_coverage
REQUIRED_EVIDENCE=("nonmalignant controls","matched assay conditions","matched endpoints",
                   "replicate metadata","independent biological review")
def audit_comparison(frame,source,*,conditions_reviewed):
    if not isinstance(source,Evidence) or not conditions_reviewed:
        raise ValueError("Comparable source and conditions review required")
    return matched_context_coverage(frame)
