import numpy as np

from peptide_al.structs import BindingCycleStats, TemperatureRun


# fraction of rounds with at least one target-candidate exterior contact
def fraction_of_rounds_bound_per_run(runs: list[TemperatureRun]) -> np.ndarray:
    return np.array([np.mean(run.interchain_contacts_per_round > 0) for run in runs])


def steepest_drop_index_and_temperature(
        temperatures: np.ndarray,
        fraction_of_rounds_bound: np.ndarray,
    ) -> tuple[int, float]:
    slopes = np.diff(fraction_of_rounds_bound) / np.diff(temperatures)
    steepest_index = int(np.argmin(slopes))  # Most negative slope: the fastest drop in binding
    steepest_temperature = temperatures[steepest_index:steepest_index + 2].mean()  # eg. (0.08 + 0.11) / 2 = 0.095

    return steepest_index, float(steepest_temperature)


def binding_cycle_stats(interchain_contacts_per_round: np.ndarray) -> BindingCycleStats:
    is_bound_per_round = interchain_contacts_per_round > 0

    contact_rounds = np.flatnonzero(is_bound_per_round)
    first_contact_round = int(contact_rounds[0]) if contact_rounds.size else None

    binding_cycle_count = int(np.count_nonzero(is_bound_per_round[:-1] & ~is_bound_per_round[1:]))

    return BindingCycleStats(
        fraction_of_rounds_bound=float(is_bound_per_round.mean()),
        first_contact_round=first_contact_round,
        binding_cycle_count=binding_cycle_count
    )


def run_with_most_binding_cycles(runs: list[TemperatureRun]) -> TemperatureRun | None:
    most_binding_cycles, most_binding_cycles_run = 0, None

    for run in runs:
        binding_cycle_count = binding_cycle_stats(run.interchain_contacts_per_round).binding_cycle_count

        if binding_cycle_count > most_binding_cycles:
            most_binding_cycles, most_binding_cycles_run = binding_cycle_count, run

    return most_binding_cycles_run
