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
    eint: int  # Within-chain contact energy
    eext: int  # Interchain contact energy: negative for a favourable interface
    esol: int  # Solvation energy
    etot: int  # Eint + Eext + Esol
    cint: int  # Within-chain contacts
    cext: int  # Interchain contacts
    ctot: int  # Cint + Cext


@dataclass
class DesignedCandidate(DesignReport):
    candidate_label: str
    design_seed: int
    pair_pdb: str


@dataclass
class TemperatureRun:
    temperature: float
    cext_per_round: np.ndarray  # One Cext per round (-W rows in statsTable)
    next_per_round: np.ndarray  # One Next per round: the native structure's interchain contacts present (-native)
    native_structure_next: int  # Next of the native structure itself, the count at which Q = 1
    lattice_viewer_files: dict[str, str] | None = None

    @property
    def q_per_round(self) -> np.ndarray:
        """Q = Next / native_structure_next: the fraction of the native interface present, 0 ... 1."""
        return self.next_per_round / self.native_structure_next


@dataclass
class BindingCycleStats:
    fraction_of_rounds_bound: float
    first_bound_round: int | None
    binding_cycle_count: int


@dataclass
class RepresentativeTemperature:
    temperature: float
    binding_cycle_count: int
    first_bound_round: int | None


@dataclass
class NativeReference:
    pdb: str                         # -native: statsTable gets Nint, Next and Ntot, this structure's contacts present
    find_lower_energy: bool = False  # -findLowestE: also save each structure found with a lower energy than pdb's


@dataclass
class LowerEnergyStructure:
    pdb: str   # lowestEnergyN{rank}.pdb: the lowest-energy structure this rank found below the native's energy
    etot: int  # Its totalE, solvation included (the same quantity as statsTable's Etot)


@dataclass
class NativeSearchResult:
    lowest_temperature_structures: list["LowestTemperatureStructure"]  # Lowest Etot first
    designed_etot: int                                         # Etot of the designed structure, solvation included
    lower_energy_structures: list[LowerEnergyStructure]        # Below designed_etot, from every seed; lowest first

    @property
    def native_structure(self) -> "LowestTemperatureStructure | LowerEnergyStructure":
        """The lowest-Etot structure the runs found: a seed's final structure or a lower-energy structure."""
        candidate_structures: list[LowestTemperatureStructure | LowerEnergyStructure] = [
            *self.lowest_temperature_structures,
            *self.lower_energy_structures
        ]

        return min(candidate_structures, key=lambda structure: structure.etot)


@dataclass
class LowestTemperatureStructure:
    seed: int
    pdb: str
    etot: int  # Etot of its last round, solvation included (statsTable)


@dataclass
class InitialDesignResult:
    design_name: str
    designed_sequence: list[str]
    etot: int
    representative_temperature: RepresentativeTemperature | None
