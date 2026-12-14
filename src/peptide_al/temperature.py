import csv
import json
from collections.abc import Callable

import numpy as np

from peptide_al.binding import (
    binding_cycle_stats,
    mean_q_per_run,
    melting_temperature_from_scan,
    run_with_most_binding_cycles,
)
from peptide_al.latticewater import LATTICEWATER_PROCESS_COUNT, run_latticewater
from peptide_al.native import interchain_contacts
from peptide_al.structs import (
    LowestTemperatureStructure,
    NativeReference,
    NativeSearchResult,
    RepresentativeTemperature,
    TemperatureRun,
)

UNBOUND_PHASE_STEPS = 1_000_000
SCAN_T_MIN, SCAN_T_MAX = 0.1, 0.7  # LATTICEWATER_PROCESS_COUNT evenly spaced temperatures between these
SCAN_STEPS_PER_ROUND = 100_000
SCAN_ROUNDS = 1_000  # total => 100 000 000 MC operations
DETAIL_HALF_WIDTH = 0.04  # Detailed temperatures span the melting temperature ± this
DETAIL_STEPS_PER_ROUND = 100_000
DETAIL_ROUNDS = 1_000
SCAN_SEED, DETAIL_SEED = 1, 101
NATIVE_SEARCH_SEEDS = [1, 2, 3]  # One native-state search per seed, over the scan's temperatures
NATIVE_SEARCH_STEPS_PER_ROUND = 100_000
NATIVE_SEARCH_ROUNDS = 100 # TODO: increase this to 1000 on remote server to exclude non-convergency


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
        native_pdb: str,
        visualise: bool = False,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> list[TemperatureRun]:
    """Simulate LATTICEWATER_PROCESS_COUNT temperatures from -minT t_min to -maxT t_max in one launch
    and return one TemperatureRun per temperature, sorted by T.

    1. Run one LatticeWater launch from start_pdb: LATTICEWATER_PROCESS_COUNT MPI processes, -lT spreads them evenly
       from t_min to t_max, -S steps_per_round, -W rounds.
    2. Per rank, keep the temperature from result.json and one Cext and one Next per round from statsTable;
       Next counts the native_pdb's interchain contacts present (-native).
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
        native=NativeReference(native_pdb),
        on_progress_callback=on_progress_callback
    )

    native_structure_next = len(interchain_contacts(native_pdb))
    temperature_runs = []

    for rank in range(LATTICEWATER_PROCESS_COUNT):
        rank_result_json = latticewater_output.result_json_per_rank[rank]
        rank_stats_table = latticewater_output.stats_table_per_rank[rank]
        rank_stats_rows = list(csv.DictReader(rank_stats_table.splitlines(), delimiter="\t"))

        temperature_run = TemperatureRun(
            temperature=json.loads(rank_result_json)["temperature"],
            cext_per_round=np.array([int(stats_row["Cext"]) for stats_row in rank_stats_rows]),
            next_per_round=np.array([int(stats_row["Next"]) for stats_row in rank_stats_rows]),
            native_structure_next=native_structure_next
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
        native_pdb: str,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> list[TemperatureRun]:
    """Like simulate_temperatures, but with parallel tempering: neighbouring temperatures swap replicas after
    every round, so each temperature samples its equilibrium mix of bound and unbound, whatever the start.

    A rank's replica changes temperature at every accepted swap, so the stats table rows of all ranks are
    regrouped by their beta column: each temperature gets one Cext and one Next per round, from whichever
    replica held it. The series are no longer one trajectory each, so they suit mean Q, not cycle counts.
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
        native=NativeReference(native_pdb),
        on_progress_callback=on_progress_callback
    )

    native_structure_next = len(interchain_contacts(native_pdb))
    stats_rows_by_beta: dict[str, list[dict[str, str]]] = {}

    for rank_stats_table in latticewater_output.stats_table_per_rank:
        for stats_row in csv.DictReader(rank_stats_table.splitlines(), delimiter="\t"):
            stats_rows_by_beta.setdefault(stats_row["beta"], []).append(stats_row)

    temperature_runs = []

    for beta, stats_rows in stats_rows_by_beta.items():
        rows_in_round_order = sorted(stats_rows, key=lambda stats_row: int(stats_row["step"]))

        temperature_run = TemperatureRun(
            temperature=1 / float(beta),  # The T column has only 2 decimals; beta = 1 / T has more
            cext_per_round=np.array([int(stats_row["Cext"]) for stats_row in rows_in_round_order]),
            next_per_round=np.array([int(stats_row["Next"]) for stats_row in rows_in_round_order]),
            native_structure_next=native_structure_next
        )
        temperature_runs.append(temperature_run)

    return sorted(temperature_runs, key=lambda temperature_run: temperature_run.temperature)


def designed_structure_etot(designed_pdb: str) -> int:
    """Etot of a structure, solvation included: a run of 0 steps, whose one statsTable row is the start itself."""
    zero_step_output = run_latticewater(designed_pdb, t_min=0.1, t_max=0.1, steps_per_round=0, rounds=1, seed=1)
    start_stats_row = next(csv.DictReader(zero_step_output.stats_table_per_rank[0].splitlines(), delimiter="\t"))

    return int(start_stats_row["Etot"])


def search_native_bound_state(
        unbound_pdb: str,
        designed_pdb: str,
        seeds: list[int] = NATIVE_SEARCH_SEEDS,
        *,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> NativeSearchResult:
    """Per seed, one run with temperature swaps from the unbound start over the scan's temperatures; keep the final
    structure of the rank that held the lowest temperature. Sorted lowest Etot first: they show whether different
    seeds find the same bound state. The native bound state is the lowest-Etot structure of all the runs found,
    final or lower-energy (NativeSearchResult.native_structure).

    The designed structure is the runs' -native reference with -findLowestE, so every rank also saves the lowest-energy
    structure it found below the designed structure's energy: LatticeWater's own check of whether the design is the
    lowest-energy state."""
    lowest_temperature_structures = []
    lower_energy_structures = []

    for seed in seeds:
        print(f"[debug] native search, seed {seed}: T {SCAN_T_MIN} .. {SCAN_T_MAX}, {NATIVE_SEARCH_ROUNDS} rounds")

        latticewater_output = run_latticewater(
            unbound_pdb,
            t_min=SCAN_T_MIN,
            t_max=SCAN_T_MAX,
            steps_per_round=NATIVE_SEARCH_STEPS_PER_ROUND,
            rounds=NATIVE_SEARCH_ROUNDS,
            seed=seed,
            process_count=LATTICEWATER_PROCESS_COUNT,
            swap_temperatures=True,
            native=NativeReference(designed_pdb, find_lower_energy=True),
            on_progress_callback=on_progress_callback
        )

        lowest_temperature_rank = latticewater_output.lowest_temperature_rank
        rank_stats_table = latticewater_output.stats_table_per_rank[lowest_temperature_rank]
        last_round_stats_row = list(csv.DictReader(rank_stats_table.splitlines(), delimiter="\t"))[-1]

        lowest_temperature_structure = LowestTemperatureStructure(
            seed=seed,
            pdb=latticewater_output.final_structure_pdb_per_rank[lowest_temperature_rank],
            etot=int(last_round_stats_row["Etot"])
        )
        lowest_temperature_structures.append(lowest_temperature_structure)
        lower_energy_structures += [
            structure for structure in latticewater_output.lower_energy_structure_per_rank if structure is not None
        ]

    return NativeSearchResult(
        lowest_temperature_structures=sorted(lowest_temperature_structures, key=lambda structure: structure.etot),
        designed_etot=designed_structure_etot(designed_pdb),
        lower_energy_structures=sorted(lower_energy_structures, key=lambda structure: structure.etot)
    )


def find_representative_temperature(designed_pdb: str) -> RepresentativeTemperature | None:
    unbound_pdb = unbind_peptide(designed_pdb)
    native_pdb = search_native_bound_state(unbound_pdb, designed_pdb).native_structure.pdb

    scan_runs = scan_temperatures_with_swaps(
        unbound_pdb,
        SCAN_T_MIN,
        SCAN_T_MAX,
        SCAN_STEPS_PER_ROUND,
        SCAN_ROUNDS,
        seed=SCAN_SEED,
        native_pdb=native_pdb
    )

    scan_temperatures = np.array([scan_run.temperature for scan_run in scan_runs])
    scan_mean_q = mean_q_per_run(scan_runs)
    print(f"[debug] scan mean Q: {np.round(scan_mean_q, 2).tolist()}")

    melting_temperature = melting_temperature_from_scan(scan_temperatures, scan_mean_q)
    print(f"[debug] mean Q crosses 0.5 at T = {melting_temperature:.3f}")

    detail_t_min = melting_temperature - DETAIL_HALF_WIDTH
    detail_t_max = melting_temperature + DETAIL_HALF_WIDTH

    detail_runs = simulate_temperatures(
        unbound_pdb,
        detail_t_min,
        detail_t_max,
        DETAIL_STEPS_PER_ROUND,
        DETAIL_ROUNDS,
        seed=DETAIL_SEED,
        native_pdb=native_pdb
    )

    best_detail_run = run_with_most_binding_cycles(detail_runs)

    if best_detail_run is None:
        print("[debug] no run completed a bound -> unbound cycle")

        return None

    best_run_cycle_stats = binding_cycle_stats(best_detail_run.q_per_round)
    best_temperature = best_detail_run.temperature
    cycle_count = best_run_cycle_stats.binding_cycle_count
    first_bound_round = best_run_cycle_stats.first_bound_round
    print(f"[debug] best T = {best_temperature:.3f}: {cycle_count} cycles, first bound round {first_bound_round}")

    return RepresentativeTemperature(
        temperature=best_temperature,
        binding_cycle_count=cycle_count,
        first_bound_round=first_bound_round
    )
