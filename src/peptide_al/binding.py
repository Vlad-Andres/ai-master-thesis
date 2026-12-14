import numpy as np

from peptide_al.structs import BindingCycleStats, TemperatureRun

BOUND_THRESHOLD_Q = 0.6         # A run turns bound at the first round with Q >= this ...
UNBOUND_THRESHOLD_Q = 0.1       # ... and unbound again at the first round with Q <= this
MELTING_THRESHOLD_MEAN_Q = 0.5  # The melting temperature is where mean Q falls through this


def mean_q_per_run(runs: list[TemperatureRun]) -> np.ndarray:
    return np.array([run.q_per_round.mean() for run in runs])


def melting_temperature_from_scan(temperatures: np.ndarray, mean_q_per_temperature: np.ndarray) -> float:
    """Where mean Q falls through MELTING_THRESHOLD_MEAN_Q, interpolated linearly between the last temperature with
    mean Q >= MELTING_THRESHOLD_MEAN_Q and the next one."""
    indices_at_or_above_threshold = np.flatnonzero(mean_q_per_temperature >= MELTING_THRESHOLD_MEAN_Q)

    if indices_at_or_above_threshold.size == 0 or indices_at_or_above_threshold[-1] == mean_q_per_temperature.size - 1:
        raise ValueError("Mean Q does not fall through 0.5 inside the scan: widen SCAN_T_MIN ... SCAN_T_MAX.")

    last_index_above = indices_at_or_above_threshold[-1]
    first_index_below = last_index_above + 1

    # np.interp needs increasing x: mean Q at the first temperature below the threshold, then at the last one above
    melting_temperature = np.interp(
        MELTING_THRESHOLD_MEAN_Q,
        [mean_q_per_temperature[first_index_below], mean_q_per_temperature[last_index_above]],
        [temperatures[first_index_below], temperatures[last_index_above]]
    )

    return float(melting_temperature)


def is_bound_per_round(q_per_round: np.ndarray) -> np.ndarray:
    """Bound from a round with Q >= BOUND_THRESHOLD_Q until the next round with Q <= UNBOUND_THRESHOLD_Q. A round in
    between keeps the state of the round before it, so a dip that stays above UNBOUND_THRESHOLD_Q is no release.
    Every run starts unbound."""
    bound_rounds_mask = np.zeros(q_per_round.size, dtype=bool)
    is_bound = False

    for round_index, round_q in enumerate(q_per_round):
        if round_q >= BOUND_THRESHOLD_Q:
            is_bound = True
        elif round_q <= UNBOUND_THRESHOLD_Q:
            is_bound = False

        bound_rounds_mask[round_index] = is_bound

    return bound_rounds_mask


def binding_cycle_stats(q_per_round: np.ndarray) -> BindingCycleStats:
    bound_rounds_mask = is_bound_per_round(q_per_round)

    bound_round_indices = np.flatnonzero(bound_rounds_mask)
    first_bound_round = int(bound_round_indices[0]) if bound_round_indices.size else None

    binding_cycle_count = int(np.count_nonzero(bound_rounds_mask[:-1] & ~bound_rounds_mask[1:]))

    return BindingCycleStats(
        fraction_of_rounds_bound=float(bound_rounds_mask.mean()),
        first_bound_round=first_bound_round,
        binding_cycle_count=binding_cycle_count
    )


def run_with_most_binding_cycles(runs: list[TemperatureRun]) -> TemperatureRun | None:
    most_binding_cycles, most_binding_cycles_run = 0, None

    for run in runs:
        binding_cycle_count = binding_cycle_stats(run.q_per_round).binding_cycle_count

        if binding_cycle_count > most_binding_cycles:
            most_binding_cycles, most_binding_cycles_run = binding_cycle_count, run

    return most_binding_cycles_run
