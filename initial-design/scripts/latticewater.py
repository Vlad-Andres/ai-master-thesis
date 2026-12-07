import shlex
import subprocess
import tempfile
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

# The repository's simulators, built with `make build`
SIMULATORS_DIRECTORY = Path(__file__).resolve().parents[2] / "simulators"
GRANCAN_EXECUTABLE = SIMULATORS_DIRECTORY / "build/bin/grancan"
AMINO_ACID_MATRIX = SIMULATORS_DIRECTORY / "matrices/Psol_Cb_4NB_2.txt"


@dataclass
class LatticeWaterOutput:
    """Raw text of the files LatticeWater result. One entry per MPI process, indexed by rank."""
    final_structure_pdb: str                       # outN0.pdb: final structure of rank 0
    result_json_per_rank: list[str]                # result.json (1 process) or result_N{rank}.json
    stats_table_per_rank: list[str]                # statsTable{rank}.txt: a header, then one row per round (-W rows)
    lattice_trajectory_per_rank: list[str] | None  # lattice-trajectory-N{rank}.tsv, only when frame_interval is given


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
        on_progress_callback: Callable[[int], None] | None = None,
    ) -> LatticeWaterOutput:
    """Run LatticeWater in a temporary folder and return its output files.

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
            "-minT", str(t_min), "-maxT", str(t_max), "-lT", "-noSwap",
            "-S", str(steps_per_round), "-W", str(rounds), "-seed", str(seed), "-resultJson", "result.json",
        ]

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
            final_structure_pdb=read_output_file("outN0.pdb"),
            result_json_per_rank=[read_output_file(name) for name in result_json_names],
            stats_table_per_rank=[read_output_file(f"statsTable{rank}.txt") for rank in ranks],
            lattice_trajectory_per_rank=lattice_trajectory_per_rank
        )
