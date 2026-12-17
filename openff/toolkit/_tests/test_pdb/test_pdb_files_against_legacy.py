"""Test a few PDB files against JSON topologies generated from the old loader.

This file is not integrated into ``test_pdb_files_against_legacy.py`` because
the new Topology objects are not identical to the old ones.
"""

from collections.abc import Collection, Mapping

import pytest

from openff.toolkit import Topology
from openff.toolkit.topology.pdb._utils import sort_tuple
from openff.toolkit.topology.pdb.ccd._ccdcache import CcdCache
from openff.toolkit.topology.pdb.residue import ResidueDefinition

from .utils import get_test_data_path, load_json_topology

FAST_PDBS: list[tuple[str, list[ResidueDefinition]]] = [
    (
        "prepared_pdbs/193l_prepared.pdb",
        [],
    ),
    (
        "3cu9_vicinal_disulfide.pdb",
        [],
    ),
    (
        "e2_7nel.pdb",
        [
            ResidueDefinition.anon_from_smiles(
                r"C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1CC[C@@H]2O",
            ),
        ],
    ),
    (
        "prepared_pdbs/ions.pdb",
        [],
    ),
    (
        "prepared_pdbs/1hje_diffchain.pdb",
        [],
    ),
    (
        "prepared_pdbs/1hje_samechain.pdb",
        [],
    ),
    (
        "1UAO.pdb",
        [],
    ),
    (
        "2MUM.pdb",
        [],
    ),
    (
        "two_butanols.pdb",
        [ResidueDefinition.anon_from_smiles("CCCCO")],
    ),
]
SLOW_PDBS: list[tuple[str, list[ResidueDefinition]]] = [
    (
        "prepared_pdbs/2hi7_prepared.pdb",
        [],
    ),
]


@pytest.mark.slow
@pytest.mark.parametrize(
    ("pdbfile", "additional_definitions"),
    SLOW_PDBS,
    ids=[pdbfile for pdbfile, _ in SLOW_PDBS],
)
def test_connectivity_and_atom_order_and_net_residue_charge_and_metadata_matches_legacy_slow(
    pdbfile: str,
    additional_definitions: list[ResidueDefinition],
    tmp_ccd_cache: CcdCache,
):
    tmp_ccd_cache.auto_download = True
    connectivity_and_atom_order_and_net_residue_charge_and_metadata_matches_legacy(
        pdbfile,
        additional_definitions,
        tmp_ccd_cache,
    )


@pytest.mark.parametrize(
    ("pdbfile", "additional_definitions"),
    FAST_PDBS,
    ids=[pdbfile for pdbfile, _ in FAST_PDBS],
)
def test_connectivity_and_atom_order_and_net_residue_charge_and_metadata_matches_legacy_fast(
    pdbfile: str,
    additional_definitions: list[ResidueDefinition],
    tmp_ccd_cache: CcdCache,
):
    tmp_ccd_cache.auto_download = True
    connectivity_and_atom_order_and_net_residue_charge_and_metadata_matches_legacy(
        pdbfile,
        additional_definitions,
        tmp_ccd_cache,
    )


def connectivity_and_atom_order_and_net_residue_charge_and_metadata_matches_legacy(
    pdbfile: str,
    additional_definitions: list[ResidueDefinition],
    residue_library: Mapping[str, Collection[ResidueDefinition]],
):
    pdb_filename = get_test_data_path(pdbfile)

    legacy_top: Topology = load_json_topology(pdb_filename.with_suffix(".topology.json.gz"))

    pablo_top = Topology.from_pdb(
        pdb_filename,
        residue_library=residue_library,
        additional_definitions=additional_definitions,
    )

    assert pablo_top.n_molecules == legacy_top.n_molecules
    for pablo_mol, legacy_mol in zip(pablo_top.molecules, legacy_top.molecules):
        assert pablo_mol.n_atoms == legacy_mol.n_atoms
        assert pablo_mol.hill_formula == legacy_mol.hill_formula
        for pablo_atom, legacy_atom in zip(pablo_mol.atoms, legacy_mol.atoms):
            assert (
                pablo_atom.name == legacy_atom.name
                or pablo_atom.metadata.get("canonical_name", None) == legacy_atom.name
            )
            assert pablo_atom.symbol == legacy_atom.symbol
            # Legacy loader converts "A000" to "10000". New loader is more
            # hygienic about this, so it needs to be stringified
            assert str(pablo_atom.metadata["residue_number"]) == legacy_atom.metadata["residue_number"]
            for key in [
                "residue_name",
                "chain_id",
                "insertion_code",
            ]:
                assert pablo_atom.metadata[key] == legacy_atom.metadata[key], f"{key} in {pablo_atom.metadata}"

        pablo_bonds = {sort_tuple((bond.atom1_index, bond.atom2_index)) for bond in pablo_mol.bonds}
        legacy_bonds = {sort_tuple((bond.atom1_index, bond.atom2_index)) for bond in legacy_mol.bonds}
        assert pablo_bonds == legacy_bonds

    for pablo_res, legacy_res in zip(pablo_top.residues, legacy_top.residues):
        pablo_res_charge, legacy_res_charge = 0, 0
        for pablo_atom, legacy_atom in zip(pablo_res.atoms, legacy_res.atoms):
            pablo_res_charge += pablo_atom.formal_charge.m_as("elementary_charge")
            legacy_res_charge += legacy_atom.formal_charge.m_as("elementary_charge")
        assert pablo_res_charge == legacy_res_charge
