import numpy as np

from scripts.structs import BindingCycleStats, LatticeSite2D, PlanarChain, TemperatureRun


def staircase_footprint(residue_count: int) -> list[LatticeSite2D]:
    """A chain of residue_count residues stepping across and up in turn."""
    return [(residue_index // 2, (residue_index + 1) // 2) for residue_index in range(residue_count)]


def straight_footprint(residue_count: int) -> list[LatticeSite2D]:
    """A chain of residue_count residues in a line."""
    return [(0, residue_index) for residue_index in range(residue_count)]


def shift_footprint(sites: list[LatticeSite2D], shift_x: int, shift_y: int) -> list[LatticeSite2D]:
    return [(x + shift_x, y + shift_y) for x, y in sites]

def rotate_footprint(sites: list[LatticeSite2D], quarter_turns: int) -> list[LatticeSite2D]:
    """A footprint turned anticlockwise about (0, 0) by quarter_turns x 90 degrees.
    A quarter turn maps (x, y) to (-y, x), so every site stays on the lattice."""
    for _ in range(quarter_turns % 4):
        sites = [(-y, x) for x, y in sites]

    return sites


def join_footprints(*motifs: list[LatticeSite2D]) -> list[LatticeSite2D]:
    """Motifs joined end to end into one chain, moved so the lower-left corner is at (0, 0).
    Each motif keeps its shape and orientation; it starts one step past the previous motif's last site,
    in the direction of its own first step. LatticeWater can't read negative coordinates, hence the move."""
    sites = list(motifs[0])

    for motif in motifs[1:]:
        (first_x, first_y), (second_x, second_y) = motif[0], motif[1]
        last_x, last_y = sites[-1]
        start_x, start_y = last_x + second_x - first_x, last_y + second_y - first_y
        sites += shift_footprint(motif, start_x - first_x, start_y - first_y)

    min_x, min_y = min(x for x, _ in sites), min(y for _, y in sites)

    return shift_footprint(sites, -min_x, -min_y)

def centre_footprint_on_target(sites: list[LatticeSite2D], target_sites: list[LatticeSite2D]) -> list[LatticeSite2D]:
    """A footprint moved so its bounding box sits in the middle of the target's.
    Half a lattice step is left over when the two differ in length by an odd number."""

    def bounding_box_middle(footprint: list[LatticeSite2D], axis: int) -> float:
        return (min(site[axis] for site in footprint) + max(site[axis] for site in footprint)) / 2

    shift = (round(bounding_box_middle(target_sites, axis) - bounding_box_middle(sites, axis)) for axis in (0, 1))

    return shift_footprint(sites, *shift)


def planar_chain_pdb_lines(chain_id: str, chain: PlanarChain, z_layer: int) -> list[str]:
    """PDB lines for one chain: a CA atom per residue at 3 x its lattice site, then TER.
    Residue numbers restart at 0 for each chain; LatticeWater stores residues by that number."""
    residues = enumerate(zip(chain.residue_names, chain.residue_sites, strict=True))
    atom_lines = [
        f"ATOM  {residue_index:5d}  CA  {residue_name} {chain_id}{residue_index:4d}   "
        f"{3 * x:8d}{3 * y:8d}{3 * z_layer:8d}   1.00 22.00"
        for residue_index, (residue_name, (x, y)) in residues
    ]

    return [*atom_lines, "TER"]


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
