import csv
import json
import os
from collections.abc import Callable

import numpy as np
from dotenv import load_dotenv

from peptide_al.binding import (
    binding_cycle_stats,
    fraction_of_rounds_bound_per_run,
    run_with_most_binding_cycles,
    steepest_drop_index_and_temperature,
)
from peptide_al.latticewater import run_latticewater
from peptide_al.paths import ENV_FILE
from peptide_al.structs import RepresentativeTemperature, TemperatureRun

UNBOUND_PHASE_STEPS = 1_000_000
SCAN_T_MIN, SCAN_T_MAX = 0.1, 0.7  # LATTICEWATER_PROCESS_COUNT evenly spaced temperatures between these
SCAN_STEPS_PER_ROUND = 100_000
SCAN_ROUNDS = 1_000  # total => 100 000 000 MC operations
DETAIL_HALF_WIDTH = 0.04  # Detailed temperatures span the steepest drop ± this
DETAIL_STEPS_PER_ROUND = 100_000
DETAIL_ROUNDS = 1_000
SCAN_SEED, DETAIL_SEED = 1, 101

# One temperature per process; set per machine in .env (at most LATTICEWATER_MAX_PROCS)
load_dotenv(ENV_FILE)
LATTICEWATER_PROCESS_COUNT = int(os.environ.get("LATTICEWATER_PROCESS_COUNT", "16"))


def unbind_peptide(designed_pdb: str, unbinding_steps: int = UNBOUND_PHASE_STEPS, seed: int = 1) -> str:
    print(f"[debug] unbinding at T = 1.0 for {unbinding_steps} steps")

    hot_run_output = run_latticewater(
        designed_pdb,
        t_min=1.0,
        t_max=1.0,
        steps_per_round=unbinding_steps,
        rounds=1,
        seed=seed
    )

    if json.loads(hot_run_output.result_json_per_rank[0])["final"]["Cext"] > 0:
        raise ValueError("The peptide is still bound after the hot phase: increase UNBOUND_PHASE_STEPS.")

    print("[debug] peptide unbound")

    return hot_run_output.final_structure_pdb


def simulate_temperatures(
        start_pdb: str,
        t_min: float,
        t_max: float,
        steps_per_round: int,
        rounds: int,
        seed: int,
        *,
        visualise: bool = False,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> list[TemperatureRun]:
    """Simulate LATTICEWATER_PROCESS_COUNT temperatures from -minT t_min to -maxT t_max in one launch
    and return one TemperatureRun per temperature, sorted by T.

    1. Run one LatticeWater launch from start_pdb: LATTICEWATER_PROCESS_COUNT MPI processes, -lT spreads them evenly
       from t_min to t_max, -S steps_per_round, -W rounds.
    2. Per rank, keep the temperature from result.json and one Cext per round from statsTable.
    3. If visualise, record one frame per round (-visualise) and attach lattice_viewer_files to every run.
    """
    print(f"[debug] simulating T {t_min:.3f} .. {t_max:.3f}, {rounds} rounds x {steps_per_round} steps, seed {seed}")

    latticewater_output = run_latticewater(
        start_pdb,
        t_min=t_min,
        t_max=t_max,
        steps_per_round=steps_per_round,
        rounds=rounds,
        seed=seed,
        process_count=LATTICEWATER_PROCESS_COUNT,
        frame_interval=steps_per_round if visualise else None,
        on_progress_callback=on_progress_callback
    )

    temperature_runs = []

    for rank in range(LATTICEWATER_PROCESS_COUNT):
        rank_result_json = latticewater_output.result_json_per_rank[rank]
        rank_stats_table = latticewater_output.stats_table_per_rank[rank]
        rank_stats_rows = csv.DictReader(rank_stats_table.splitlines(), delimiter="\t")

        temperature_run = TemperatureRun(
            temperature=json.loads(rank_result_json)["temperature"],
            interchain_contacts_per_round=np.array([int(row["Cext"]) for row in rank_stats_rows])
        )

        if visualise and latticewater_output.lattice_trajectory_per_rank is not None:
            rank_trajectory = latticewater_output.lattice_trajectory_per_rank[rank]
            temperature_run.lattice_viewer_files = {
                "lattice-trajectory.tsv": rank_trajectory.partition("frame\t1001\n")[0],
                "statsTable.txt": rank_stats_table,
                "result.json": rank_result_json
            }

        temperature_runs.append(temperature_run)

    return sorted(temperature_runs, key=lambda temperature_run: temperature_run.temperature)


def scan_temperatures_with_swaps(
        start_pdb: str,
        t_min: float,
        t_max: float,
        steps_per_round: int,
        rounds: int,
        seed: int,
        *,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> list[TemperatureRun]:
    """Like simulate_temperatures, but with parallel tempering: neighbouring temperatures swap replicas after
    every round, so each temperature samples its equilibrium mix of bound and unbound, whatever the start.

    A rank's replica changes temperature at every accepted swap, so the stats table rows of all ranks are
    regrouped by their beta column: each temperature gets one Cext per round, from whichever replica held it.
    The Cext series are no longer one trajectory each, so they suit the bound fraction, not cycle counts.
    """
    print(f"[debug] simulating T {t_min:.3f} .. {t_max:.3f} with swaps, {rounds} rounds x {steps_per_round} steps")

    latticewater_output = run_latticewater(
        start_pdb,
        t_min=t_min,
        t_max=t_max,
        steps_per_round=steps_per_round,
        rounds=rounds,
        seed=seed,
        process_count=LATTICEWATER_PROCESS_COUNT,
        swap_temperatures=True,
        on_progress_callback=on_progress_callback
    )

    stats_rows_by_beta: dict[str, list[dict[str, str]]] = {}

    for rank_stats_table in latticewater_output.stats_table_per_rank:
        for stats_row in csv.DictReader(rank_stats_table.splitlines(), delimiter="\t"):
            stats_rows_by_beta.setdefault(stats_row["beta"], []).append(stats_row)

    temperature_runs = [
        TemperatureRun(
            temperature=1 / float(beta),  # The T column has only 2 decimals; beta = 1 / T has more
            interchain_contacts_per_round=np.array(
                [int(row["Cext"]) for row in sorted(stats_rows, key=lambda stats_row: int(stats_row["step"]))]
            )
        )
        for beta, stats_rows in stats_rows_by_beta.items()
    ]

    return sorted(temperature_runs, key=lambda temperature_run: temperature_run.temperature)


def find_representative_temperature(designed_pdb: str) -> RepresentativeTemperature | None:
    unbound_pdb = unbind_peptide(designed_pdb)

    scan_runs = scan_temperatures_with_swaps(
        unbound_pdb,
        SCAN_T_MIN,
        SCAN_T_MAX,
        SCAN_STEPS_PER_ROUND,
        SCAN_ROUNDS,
        seed=SCAN_SEED
    )

    scan_temperatures = np.array([scan_run.temperature for scan_run in scan_runs])
    scan_fractions_of_rounds_bound = fraction_of_rounds_bound_per_run(scan_runs)
    print(f"[debug] scan fractions of rounds bound: {np.round(scan_fractions_of_rounds_bound, 2).tolist()}")

    _, steepest_temperature = steepest_drop_index_and_temperature(scan_temperatures, scan_fractions_of_rounds_bound)
    print(f"[debug] steepest drop at T = {steepest_temperature:.3f}")

    detail_t_min = steepest_temperature - DETAIL_HALF_WIDTH
    detail_t_max = steepest_temperature + DETAIL_HALF_WIDTH

    detail_runs = simulate_temperatures(
        unbound_pdb,
        detail_t_min,
        detail_t_max,
        DETAIL_STEPS_PER_ROUND,
        DETAIL_ROUNDS,
        seed=DETAIL_SEED
    )

    best_detail_run = run_with_most_binding_cycles(detail_runs)

    if best_detail_run is None:
        print("[debug] no run completed a bound -> unbound cycle")

        return None

    best_run_cycle_stats = binding_cycle_stats(best_detail_run.interchain_contacts_per_round)
    best_temperature = best_detail_run.temperature
    cycle_count = best_run_cycle_stats.binding_cycle_count
    first_contact_round = best_run_cycle_stats.first_contact_round
    print(f"[debug] best T = {best_temperature:.3f}: {cycle_count} cycles, first contact round {first_contact_round}")

    return RepresentativeTemperature(
        temperature=best_temperature,
        binding_cycle_count=cycle_count,
        first_contact_round=first_contact_round
    )
