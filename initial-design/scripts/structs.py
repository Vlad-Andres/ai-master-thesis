from dataclasses import dataclass

import numpy as np

type LatticeSite2D = tuple[int, int]
type LatticeSite3D = tuple[int, int, int]


@dataclass
class PlanarChain:
    residue_names: list[str]
    residue_sites: list[LatticeSite2D]


@dataclass
class DesignReport:
    designed_sequence: list[str]
    internal_energy: int      # Eint
    interchain_energy: int    # Eext
    solvation_energy: int     # Esol
    total_energy: int         # Etot
    internal_contacts: int    # Cint
    interchain_contacts: int  # Cext
    total_contacts: int       # Ctot


@dataclass
class DesignedCandidate(DesignReport):
    candidate_label: str
    design_seed: int
    pair_pdb: str


@dataclass
class TemperatureRun:
    temperature: float
    interchain_contacts_per_round: np.ndarray  # One Cext per round (-W rows in statsTable)
    lattice_viewer_files: dict[str, str] | None = None


@dataclass
class BindingCycleStats:
    fraction_of_rounds_bound: float
    first_contact_round: int | None
    binding_cycle_count: int


@dataclass
class RepresentativeTemperature:
    temperature: float
    binding_cycle_count: int
    first_contact_round: int | None


@dataclass
class InitialDesignResult:
    design_name: str
    designed_sequence: list[str]
    total_energy: int
    representative_temperature: RepresentativeTemperature | None
