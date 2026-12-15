"""Evaluation-only microscopy API."""
from .core import Evidence,disjoint_groups
from ..evaluation import binary_mask_metrics

REQUIRED_EVIDENCE=("original annotated images","slide/patient grouping",
                   "disjoint held-out slides","instance and class-wise evaluation")
def evaluate_mask(reference,predicted,source,train_slides,test_slides):
    if not isinstance(source,Evidence): raise ValueError("Evidence required")
    disjoint_groups(train_slides,test_slides)
    return binary_mask_metrics(reference,predicted)
