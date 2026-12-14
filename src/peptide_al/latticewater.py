import csv
import os
import shlex
import subprocess
import tempfile
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from dotenv import load_dotenv

from peptide_al.paths import ENV_FILE, SIMULATORS_DIRECTORY
from peptide_al.structs import LatticeSite3D, LowerEnergyStructure, NativeReference

# The repository's simulators, built with `make build`
GRANCAN_EXECUTABLE = SIMULATORS_DIRECTORY / "build/bin/grancan"
AMINO_ACID_MATRIX = SIMULATORS_DIRECTORY / "matrices/Psol_Cb_4NB_2.txt"
# One temperature per process; set per machine in .env (at most LATTICEWATER_MAX_PROCS)
load_dotenv(ENV_FILE)
LATTICEWATER_PROCESS_COUNT = int(os.environ.get("LATTICEWATER_PROCESS_COUNT", "16"))
LATTICE_BOX_SIZE = 80  # LatticeWater's periodic box: LX = LY = LZ = 80 (Pos.hpp); PDB sites wrap into 0 ... 79


def read_lattice_chains(pdb_text: str) -> list[list[tuple[str, LatticeSite3D]]]:
    """The chains of a lattice PDB, each a list of (residue name, lattice site).
    One residue per ATOM line; the PDB stores 3 x the lattice site, and TER ends a chain."""
    chains: list[list[tuple[str, LatticeSite3D]]] = [[]]

    for line in pdb_text.splitlines():
        if line.startswith("TER"):
            chains.append([])
        elif line.startswith("ATOM"):
            # Characters 18-20: the residue name; characters 31+: x y z, then occupancy and B-factor
            x, y, z = (round(float(coordinate) / 3) for coordinate in line[30:].split()[:3])
            chains[-1].append((line[17:20], (x, y, z)))

    return [chain for chain in chains if chain]  # The last TER leaves an empty chain behind


@dataclass
class LatticeWaterOutput:
    """Raw text of the files LatticeWater result. One entry per MPI process, indexed by rank."""
    final_structure_pdb_per_rank: list[str]        # outN{rank}.pdb: final structure of each rank
    result_json_per_rank: list[str]                # result.json (1 process) or result_N{rank}.json
    stats_table_per_rank: list[str]                # statsTable{rank}.txt: a header, then one row per round (-W rows)
    lattice_trajectory_per_rank: list[str] | None  # lattice-trajectory-N{rank}.tsv, only when frame_interval is given
    lower_energy_structure_per_rank: list[LowerEnergyStructure | None]  # Only with native.find_lower_energy

    @property
    def final_structure_pdb(self) -> str:
        return self.final_structure_pdb_per_rank[0]

    @property
    def lowest_temperature_rank(self) -> int:
        """The rank that ran the lowest temperature in the last round. Without swaps that never changes;
        with swaps the temperatures move between ranks, and each stats table's last row has its rank's beta."""
        last_round_betas = [
            float(list(csv.DictReader(stats_table.splitlines(), delimiter="\t"))[-1]["beta"])
            for stats_table in self.stats_table_per_rank
        ]

        return last_round_betas.index(max(last_round_betas))  # beta = 1 / T: the highest beta is the lowest T

    @property
    def final_chains(self) -> list[list[tuple[str, LatticeSite3D]]]:
        return read_lattice_chains(self.final_structure_pdb)


def wait_for_simulator(
        simulator_process: subprocess.Popen[bytes],
        temp_run_directory: Path,
        on_progress_callback: Callable[[int], None] | None,
    ) -> None:
    try:
        while simulator_process.poll() is None:  # returns None while it's running
            # Processes stay in step, so rank 0's stats table (a header, then one row per round) shows progress
            rank_0_stats_table_path = temp_run_directory / "statsTable0.txt"

            if on_progress_callback is not None and rank_0_stats_table_path.exists():
                on_progress_callback(max(rank_0_stats_table_path.read_text().count("\n") - 1, 0))

            time.sleep(1)
    except BaseException:  # e.g. an interrupted kernel: stop the simulator too
        simulator_process.terminate()
        simulator_process.wait()
        raise


def read_lower_energy_structure(temp_run_directory: Path, rank: int) -> LowerEnergyStructure | None:
    """lowestEnergyN{rank}.pdb and .txt, written by -findLowestE when the rank found a structure below the native's
    energy; the .txt ends with a line `totalE -2931`."""
    pdb_path = temp_run_directory / f"lowestEnergyN{rank}.pdb"

    if not pdb_path.exists():
        return None

    stats_lines = (temp_run_directory / f"lowestEnergyN{rank}.txt").read_text().splitlines()
    total_e_line = next(line for line in stats_lines if line.startswith("totalE"))

    return LowerEnergyStructure(pdb=pdb_path.read_text(), etot=int(total_e_line.split()[1]))


def run_latticewater(
        input_pdb: str,
        t_min: float,
        t_max: float,
        steps_per_round: int,
        rounds: int,
        seed: int,
        *,
        process_count: int = 1,
        frame_interval: int | None = None,
        swap_temperatures: bool = False,
        native: NativeReference | None = None,
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> LatticeWaterOutput:
    """Run LatticeWater in a temporary folder and return its output files.

    swap_temperatures: let neighbouring temperatures swap replicas after every round (parallel tempering);
    without it every process keeps its temperature (-noSwap).
    native: a reference structure (-native): statsTable then also has Nint, Next and Ntot, the contacts of
    that structure present in each round, within chains, between chains and in total. With find_lower_energy
    (-findLowestE), each rank also saves the lowest-energy structure it finds below the reference's energy.
    on_progress_callback: optional function called about once a second while the simulator runs,
    with one argument, the number of rounds finished so far.
    """
    with tempfile.TemporaryDirectory() as temp_run_path:
        temp_run_directory = Path(temp_run_path)
        (temp_run_directory / "input.pdb").write_text(input_pdb)

        simulator_command: list[str | Path] = [
            GRANCAN_EXECUTABLE,
            "-i", "input.pdb", "-NewPotential",
            "-aa", AMINO_ACID_MATRIX,
            "-indxWater", "20",
            "-minT", str(t_min), "-maxT", str(t_max), "-lT",
            "-S", str(steps_per_round), "-W", str(rounds), "-seed", str(seed), "-resultJson", "result.json",
        ]

        if not swap_temperatures:
            simulator_command += ["-noSwap"]

        if native is not None:
            (temp_run_directory / "native.pdb").write_text(native.pdb)
            simulator_command += ["-native", "native.pdb", *(["-findLowestE"] if native.find_lower_energy else [])]

        if frame_interval is not None:
            simulator_command += ["-visualise", "-frameEvery", str(frame_interval)]

        if process_count > 1:
            # Allow processes to share cores so > cores
            simulator_command = ["mpirun", "--map-by", ":OVERSUBSCRIBE", "-np", str(process_count), *simulator_command]

        print(f"[debug] in {temp_run_directory}: {shlex.join(map(str, simulator_command))}")

        with (temp_run_directory / "stdout.txt").open("w") as log_file:
            simulator_process = subprocess.Popen(
                simulator_command,
                cwd=temp_run_directory,
                stdout=log_file,
                stderr=subprocess.STDOUT
            )

            wait_for_simulator(simulator_process, temp_run_directory, on_progress_callback)

        if simulator_process.returncode:
            simulator_log_tail = (temp_run_directory / "stdout.txt").read_text()[-2000:]
            raise RuntimeError(f"LatticeWater failed:\n{simulator_log_tail}")

        ranks = range(process_count)

        def read_output_file(file_name: str) -> str:
            return (temp_run_directory / file_name).read_text()

        result_json_names = [f"result_N{rank}.json" for rank in ranks] if process_count > 1 else ["result.json"]
        lattice_trajectory_per_rank = None

        if frame_interval is not None:
            lattice_trajectory_per_rank = [read_output_file(f"lattice-trajectory-N{rank}.tsv") for rank in ranks]

        return LatticeWaterOutput(
            final_structure_pdb_per_rank=[read_output_file(f"outN{rank}.pdb") for rank in ranks],
            result_json_per_rank=[read_output_file(name) for name in result_json_names],
            stats_table_per_rank=[read_output_file(f"statsTable{rank}.txt") for rank in ranks],
            lattice_trajectory_per_rank=lattice_trajectory_per_rank,
            lower_energy_structure_per_rank=[read_lower_energy_structure(temp_run_directory, rank) for rank in ranks]
        )
