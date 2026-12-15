"""Calibration evaluation contract; does not generate therapeutic simulations."""
from .core import Evidence,disjoint_groups
from .oncovalidate import evaluate_forecast

def calibration_plan(training_experiments,held_out_experiments,source):
    if not isinstance(source,Evidence): raise ValueError("Evidence required")
    return {**disjoint_groups(training_experiments,held_out_experiments),
            "status":"unfitted_calibration_plan",
            "requirements":["document observed time window","freeze model before held-out scoring",
                            "compare simple baseline","quantify uncertainty","no patient-level claims"]}
