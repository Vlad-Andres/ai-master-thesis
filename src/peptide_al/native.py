from peptide_al.latticewater import LATTICE_BOX_SIZE, read_lattice_chains

type ResidueId = tuple[int, int]  # (chain index, residue index), as LatticeWater numbers them
type InterchainContact = tuple[ResidueId, ResidueId]  # Lower chain index first


def interchain_contacts(pdb_text: str) -> set[InterchainContact]:
    """Every pair of residues on neighbouring lattice sites in different chains: the contacts LatticeWater
    counts as Cext (threonine included) and, for the native structure, as its native interchain contacts.
    The box is periodic, so a site at x = 79 touches one at x = 0."""
    residue_at_site = {
        site: (chain_index, residue_index)
        for chain_index, chain in enumerate(read_lattice_chains(pdb_text))
        for residue_index, (_, site) in enumerate(chain)
    }
    contacts: set[InterchainContact] = set()

    for (x, y, z), residue_id in residue_at_site.items():
        # Only the + neighbour on each axis, so every pair is found once
        for neighbour_site in (
            ((x + 1) % LATTICE_BOX_SIZE, y, z),
            (x, (y + 1) % LATTICE_BOX_SIZE, z),
            (x, y, (z + 1) % LATTICE_BOX_SIZE)
        ):
            neighbour_residue_id = residue_at_site.get(neighbour_site)

            if neighbour_residue_id is not None and neighbour_residue_id[0] != residue_id[0]:
                contacts.add((min(residue_id, neighbour_residue_id), max(residue_id, neighbour_residue_id)))

    return contacts


def shared_interface_fraction(structure_pdb: str, reference_pdb: str) -> float:
    """The fraction of the reference's interchain contacts that the structure also has: Q of the structure,
    with the reference as native."""
    reference_contacts = interchain_contacts(reference_pdb)

    return len(interchain_contacts(structure_pdb) & reference_contacts) / len(reference_contacts)
