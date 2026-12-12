"""Initial design pipeline: phase 1 (design) then phase 2 (representative temperature) for a target PDB.

Writes design_1.pdb ... design_N.pdb and results.json (one entry per design, updated after each one)
to the output folder.

Usage, from anywhere in the repository:
    uv run peptide-al data/targets/target.pdb runs/pipeline
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from peptide_al.design import DESIGN_SEEDS, N_BEST_DESIGNS, design_best_candidates_for_target, save_design_pdbs
from peptide_al.structs import InitialDesignResult
from peptide_al.temperature import find_representative_temperature


def run_initial_design_pipeline(
        target_pdb: str,
        output_folder: str | Path,
        design_seeds: list[int] = DESIGN_SEEDS,
        n_best_designs: int = N_BEST_DESIGNS,
    ) -> list[InitialDesignResult]:
    output_folder = Path(output_folder)
    print(f"[debug] phase 1: designing candidates, output in {output_folder}")

    best_designs = design_best_candidates_for_target(target_pdb, design_seeds, n_best_designs)
    pdb_paths = save_design_pdbs(best_designs, output_folder)

    results = []

    for design_number, (design, pdb_path) in enumerate(zip(best_designs, pdb_paths, strict=True), 1):
        sequence_text = " ".join(design.designed_sequence)
        print(f"[debug] phase 2 for {pdb_path.stem} ({design_number}/{len(best_designs)}): {sequence_text}")

        result = InitialDesignResult(
            design_name=pdb_path.stem,
            designed_sequence=design.designed_sequence,
            total_energy=design.total_energy,
            representative_temperature=find_representative_temperature(design.pair_pdb)
        )
        results.append(result)

        results_json = json.dumps([asdict(result) for result in results], indent=1)
        (output_folder / "results.json").write_text(results_json + "\n")

    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("target", type=Path, help="target PDB: one planar chain (chain A)")
    parser.add_argument("output", type=Path, help="folder for design_*.pdb and results.json")
    parser.add_argument(
        "--seeds",
        type=int,
        nargs="+",
        default=DESIGN_SEEDS,
        help=f"design seeds (default: {DESIGN_SEEDS})"
    )
    parser.add_argument(
        "--n-best",
        type=int,
        default=N_BEST_DESIGNS,
        help=f"designs to keep (default: {N_BEST_DESIGNS})"
    )
    arguments = parser.parse_args()

    for result in run_initial_design_pipeline(
        arguments.target.read_text(),
        arguments.output,
        arguments.seeds,
        arguments.n_best
    ):
        print(result)


if __name__ == "__main__":
    main()
