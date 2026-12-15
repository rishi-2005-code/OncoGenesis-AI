"""Independent evaluation gates and uncertainty reporting."""
from .core import Evidence,disjoint_groups
from ..evaluation import external_rank_metrics,forecast_metrics

def evaluate_external(predictions,observations,source,*,identity_reviewed,endpoint_aligned):
    if not isinstance(source,Evidence) or not identity_reviewed or not endpoint_aligned:
        raise ValueError("Source, chemical identity review and endpoint alignment required")
    return external_rank_metrics(predictions,observations)

def evaluate_forecast(frame,training_experiments,held_out_experiments,source):
    if not isinstance(source,Evidence): raise ValueError("Evidence required")
    split=disjoint_groups(training_experiments,held_out_experiments)
    if set(frame.experiment_id)!=set(held_out_experiments):
        raise ValueError("Forecast rows must match declared held-out experiments")
    return {**split,**forecast_metrics(frame)}
