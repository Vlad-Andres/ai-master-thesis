import subprocess
import tempfile
from dataclasses import asdict
from pathlib import Path

from scripts.helpers import (
    centre_footprint_on_target,
    planar_chain_pdb_lines,
    shift_footprint,
    staircase_footprint,
    straight_footprint,
    rotate_footprint,
)
from scripts.latticewater import AMINO_ACID_MATRIX, GRANCAN_EXECUTABLE
from scripts.structs import DesignedCandidate, DesignReport, PlanarChain

N_BEST_DESIGNS = 5
DESIGN_SEEDS = [42, 43, 44, 45, 46]  # 5 iterations


def read_planar_chain(pdb_text: str) -> PlanarChain:
    """Residue names and (x, y) lattice sites of the first chain in a planar lattice PDB,
    moved so the lower-left corner of its footprint is at (0, 0)."""
    residue_names, residue_sites, z_layers = [], [], set()

    for line in pdb_text.splitlines():
        if line.startswith("TER"):  # Stop reading at the end of the first chain
            break

        # One residue per CA atom, every other record is skipped
        # Characters 13-16 = line[12:16]: the atom name, padded with spaces, e.g. " CA "
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            # Characters 31+ = line[30:]: x y z, then occupancy and B-factor; keep x y z
            # Lattice PDBs store 3 x the lattice position, so divide by 3
            x, y, z = (round(float(coordinate) / 3) for coordinate in line[30:].split()[:3])
            residue_names.append(line[17:20])  # Characters 18-20: three-letter residue name, e.g. ALA
            residue_sites.append((x, y))
            z_layers.add(z)

    # All residues must share one z, otherwise the chain is not planar
    if len(z_layers) != 1:
        raise ValueError("The target needs a chain of CA atoms in a single xy plane.")

    # Shift so every footprint starts at (0, 0); this lines up target and candidates
    min_x, min_y = min(x for x, _ in residue_sites), min(y for _, y in residue_sites)

    return PlanarChain(residue_names, [(x - min_x, y - min_y) for x, y in residue_sites])


def create_alanine_candidates_for_target(target: PlanarChain) -> tuple[PlanarChain, dict[str, PlanarChain]]:
    residue_count = len(target.residue_sites)
    alanine_residue_names = ["ALA"] * residue_count

    staircase_sites = centre_footprint_on_target(staircase_footprint(residue_count), target.residue_sites)
    straight_sites = centre_footprint_on_target(straight_footprint(residue_count), target.residue_sites)

    candidates = {
        "Target footprint replication": PlanarChain(alanine_residue_names, target.residue_sites),
        "Diagonal staircase": PlanarChain(alanine_residue_names, staircase_sites),
        "Straight": PlanarChain(alanine_residue_names, straight_sites),
    }

    # Shift everything so the lower-left corner of the bounding box is at (0, 0)
    all_sites = [site for candidate in candidates.values() for site in candidate.residue_sites]
    shift_x, shift_y = (-min(site[axis] for site in all_sites) for axis in (0, 1))

    target = PlanarChain(target.residue_names, shift_footprint(target.residue_sites, shift_x, shift_y))
    candidates = {
        label: PlanarChain(candidate.residue_names, shift_footprint(candidate.residue_sites, shift_x, shift_y))
        for label, candidate in candidates.items()
    }

    return target, candidates


def build_target_candidate_pair_pdb(target: PlanarChain, candidate: PlanarChain) -> str:
    """The target and one candidate as the text of one lattice PDB."""
    # LIG freezes and locks the target. The target goes in layer 0 and the candidate
    # one layer above it, in layer 1
    pdb_lines = ["MODEL", "LIG", *planar_chain_pdb_lines("A", target, 0), *planar_chain_pdb_lines("B", candidate, 1)]

    return "\n".join(pdb_lines) + "\n"


def sequence_design_flags(seed: int) -> list[str | Path]:
    """The settings of `design-candidates-for-target-P1.sh`, with one seed fixed so a rerun repeats."""
    return [
        "-NewPotential",
        "-minT", "0.12", "-maxT", "0.12",
        "-S", "20000000", "-W", "1",
        "-aa", AMINO_ACID_MATRIX,
        "-designT", "40", "-indxWater", "20", "-seed", str(seed),
    ]


def run_sequence_design(pair_pdb: str, seed: int) -> tuple[str, str]:
    """Run the design phase on one target-candidate pair; return design.pdb and design.out."""
    with tempfile.TemporaryDirectory() as temp_run_path:
        temp_run_directory = Path(temp_run_path)

        # Write the target-candidate pair to a PDB for the design program
        (temp_run_directory / "input.pdb").write_text(pair_pdb)

        design_process = subprocess.run(
            [GRANCAN_EXECUTABLE, "-i", "input.pdb", *sequence_design_flags(seed)],
            cwd=temp_run_directory,
            capture_output=True,
            text=True,
            check=False
        )

        # Error handle
        if design_process.returncode or not (temp_run_directory / "design.pdb").exists():
            design_output = design_process.stdout[-2000:] + design_process.stderr
            raise RuntimeError(f"Design with seed {seed} failed:\n{design_output}")

        return (temp_run_directory / "design.pdb").read_text(), (temp_run_directory / "design.out").read_text()


def read_design_report(design_out_text: str) -> DesignReport:
    """The candidate's designed sequence, with the pair's energies and contact counts,
    from one design.out. Esol is always 0: the design program's solvation term is Wstats' solvE."""
    report_lines = design_out_text.splitlines()

    # Chain 0 is the frozen target, chain 1 the candidate
    designed_sequence = report_lines[report_lines.index("chain no:1") + 1].split()

    # The two stats lines, `Eint -89 Eext -25 Esol 0 Etot -114` and `Cint 12 Cext 4 Ctot 16`,
    # read as {"Eint": -89, ...}: Eext/Cext count the interchain (candidate-target) contacts,
    # Eint/Cint the candidate's and the target's own internal ones
    stat_values_by_name: dict[str, int] = {}

    for line in report_lines:
        if line.startswith(("Eint", "Cint")):
            stat_fields = line.split()
            stat_values_by_name.update(zip(stat_fields[::2], map(int, stat_fields[1::2]), strict=True))

    return DesignReport(
        designed_sequence=designed_sequence,
        internal_energy=stat_values_by_name["Eint"],
        interchain_energy=stat_values_by_name["Eext"],
        solvation_energy=stat_values_by_name["Esol"],
        total_energy=stat_values_by_name["Etot"],
        internal_contacts=stat_values_by_name["Cint"],
        interchain_contacts=stat_values_by_name["Cext"],
        total_contacts=stat_values_by_name["Ctot"]
    )


# One design per candidate per seed
def design_every_candidate_with_every_seed(
        target: PlanarChain,
        candidates: dict[str, PlanarChain],
        design_seeds: list[int],
    ) -> list[DesignedCandidate]:
    designed_candidates = []

    for candidate_label, candidate in candidates.items():
        for design_seed in design_seeds:
            print(f"[debug] designing {candidate_label!r} with seed {design_seed}")

            input_pair_pdb = build_target_candidate_pair_pdb(target, candidate)
            designed_pair_pdb, design_out_text = run_sequence_design(input_pair_pdb, design_seed)

            design_report = read_design_report(design_out_text)
            sequence_text = " ".join(design_report.designed_sequence)
            total_energy, interchain_contacts = design_report.total_energy, design_report.interchain_contacts
            print(f"[debug]   -> {sequence_text}  Etot {total_energy}  Cext {interchain_contacts}")

            designed_candidate = DesignedCandidate(
                **asdict(design_report),
                candidate_label=candidate_label,
                design_seed=design_seed,
                pair_pdb=designed_pair_pdb
            )
            designed_candidates.append(designed_candidate)

    return designed_candidates


def sort_designs_by_lowest_total_energy(designs: list[DesignedCandidate]) -> list[DesignedCandidate]:
    # sorted() is stable, so designs that tie keep candidate-then-seed order
    return sorted(designs, key=lambda design: design.total_energy)


def save_design_pdbs(designs: list[DesignedCandidate], output_folder: str | Path) -> list[Path]:
    output_folder = Path(output_folder)
    output_folder.mkdir(parents=True, exist_ok=True)

    pdb_paths = []

    for rank, design in enumerate(designs, 1):
        pdb_path = output_folder / f"design_{rank}.pdb"
        pdb_path.write_text(design.pair_pdb)
        print(f"[debug] saved {pdb_path} (Etot {design.total_energy})")

        pdb_paths.append(pdb_path)

    return pdb_paths


def design_best_candidates_for_target(
        target_pdb: str,
        design_seeds: list[int] = DESIGN_SEEDS,
        n_best_designs: int = N_BEST_DESIGNS,
    ) -> list[DesignedCandidate]:
    target = read_planar_chain(target_pdb)
    print(f"[debug] target has {len(target.residue_sites)} residues: {' '.join(target.residue_names)}")

    target, candidates = create_alanine_candidates_for_target(target)
    design_count = len(candidates) * len(design_seeds)
    print(f"[debug] {len(candidates)} candidates x {len(design_seeds)} seeds = {design_count} designs")

    designs = design_every_candidate_with_every_seed(target, candidates, design_seeds)

    best_designs = sort_designs_by_lowest_total_energy(designs)[:n_best_designs]
    best_total_energies = [best_design.total_energy for best_design in best_designs]
    print(f"[debug] kept the best {len(best_designs)}, Etot: {best_total_energies}")

    return best_designs
