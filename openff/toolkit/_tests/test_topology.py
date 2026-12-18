"""
Tests for Topology

"""

import itertools
import re
import tempfile
from collections import defaultdict
from copy import deepcopy
from io import StringIO
from pathlib import Path

import numpy as np
import openmm.app
import openmm.unit
import pytest
from openff.units.openmm import from_openmm
from openff.utilities import skip_if_missing

from openff.toolkit import Molecule, Quantity, Topology, unit
from openff.toolkit._tests.create_molecules import (
    create_ammonia,
    create_cyclohexane,
    create_ethanol,
    create_reversed_ethanol,
    create_water,
    cyx_hierarchy_added,
    dipeptide,
    dipeptide_hierarchy_added,
    dipeptide_residues_perceived,
    ethane_from_smiles,
    ethene_from_smiles,
    propane_from_smiles,
    toluene_from_sdf,
    topology_with_metadata,
)
from openff.toolkit._tests.utils import (
    get_data_file_path,
    requires_openeye,
    requires_pkg,
    requires_rdkit,
)
from openff.toolkit.topology import (
    Atom,
    ImproperDict,
    TagSortedDict,
    ValenceDict,
)
from openff.toolkit.topology._mm_molecule import _SimpleMolecule
from openff.toolkit.utils import (
    BASIC_CHEMINFORMATICS_TOOLKITS,
    OPENEYE_AVAILABLE,
    RDKIT_AVAILABLE,
    OpenEyeToolkitWrapper,
    RDKitToolkitWrapper,
)
from openff.toolkit.utils.exceptions import (
    AmbiguousAtomChemicalAssignment,
    AmbiguousBondChemicalAssignment,
    AtomNotInTopologyError,
    BondNotInTopologyError,
    DuplicateUniqueMoleculeError,
    HierarchyIteratorNameConflictError,
    IncompatibleUnitError,
    InvalidBoxVectorsError,
    InvalidPeriodicityError,
    MissingConformersError,
    MissingUniqueMoleculesError,
    MoleculeNotInTopologyError,
    NonUniqueSubstructureName,
    PDBMoleculeHasNoncontiguousAtomIndicesError,
    SubstructureAtomSmartsInvalid,
    SubstructureBondSmartsInvalid,
    UnassignedChemistryInPDBError,
    VirtualSitesUnsupportedError,
    WrongShapeError,
)


def assert_tuple_of_atoms_equal(atom_tuples1, atom_tuples2, transformed_dict_cls=ValenceDict):
    """Check that two lists of atoms are the same.

    The function compares that the parent molecules are isomorphic and
    that the molecule index is the same.
    """
    assert len(atom_tuples1) == len(atom_tuples2)

    # They are atoms of isomorphic molecules. We assume here that all
    # atoms in the same list of tuples belong to the same molecule so
    # that we can perform the check only once.
    molecule1 = atom_tuples1[0][0]._molecule
    molecule2 = atom_tuples2[0][0]._molecule
    assert molecule1 == molecule2
    for atom_tuple in atom_tuples1:
        for a in atom_tuple:
            assert a._molecule is molecule1
    for atom_tuple in atom_tuples2:
        for a in atom_tuple:
            assert a._molecule is molecule2

    # All atoms are equal. Use ValenceDict for this
    atom_indices = []
    for atom_tuples in [atom_tuples1, atom_tuples2]:
        valence_dict = transformed_dict_cls()
        for atom_tuple in atom_tuples:
            key = tuple(a.molecule_atom_index for a in atom_tuple)
            valence_dict[key] = atom_tuple
        atom_indices.append(valence_dict)
    assert set(atom_indices[0]) == set(atom_indices[1])


# IF we've done our jobs right, it shouldn't matter which toolkit the tests for Topology run using (both's behaviors
# should be indistinguishable)
def test_cheminformatics_toolkit_is_installed():
    """Ensure that at least one supported cheminformatics toolkit is installed."""
    if not (RDKIT_AVAILABLE) and not (OPENEYE_AVAILABLE):
        msg = "No supported cheminformatics toolkits are installed. Please install a supported toolkit:\n"
        msg += str(BASIC_CHEMINFORMATICS_TOOLKITS)
        raise Exception(msg)


@pytest.fixture()
def mixed_topology():
    return Topology.from_molecules(
        [
            create_ethanol(),
            create_ethanol(),
            _SimpleMolecule.from_molecule(create_ethanol()),
            _SimpleMolecule.from_molecule(create_ethanol()),
        ]
    )


# TODO: Refactor this to pytest
class TestTopology:
    def test_empty(self):
        """Test creation of empty topology"""
        topology = Topology()
        assert topology.n_molecules == 0
        assert topology.n_unique_molecules == 0
        assert topology.n_atoms == 0
        assert topology.n_bonds == 0
        assert topology.box_vectors is None
        assert not topology.is_periodic
        assert len(topology.constrained_atom_pairs.items()) == 0

    def test_add_molecule_index(self):
        """Ensure the index of added molecules is 0-indexed."""
        topology = Topology()

        index = topology.add_molecule(create_ammonia())

        assert index == 0 == topology.n_molecules - 1

        # Ensure that same index can immediately be used as a lookup
        topology.molecule(index)

        next_index = topology.add_molecule(create_ethanol())

        assert next_index == 1 == topology.n_molecules - 1

    def test_from_molecule_bad_argument(self):
        with pytest.raises(
            ValueError,
            match=r"Invalid type.*Topology",
        ):
            topology = Topology()

            topology.add_molecule(create_water().to_topology())

    @pytest.mark.timeout(10)
    def test_add_molecules(self):
        water = create_water()

        topology = Topology()

        indices = topology.add_molecules(10_000 * [water])

        assert topology.n_molecules == 10_000

        assert indices == [*range(10_000)]

    def test_from_molecule_nonlist(self):
        topology = Topology()

        with pytest.raises(
            ValueError,
            match=r"Invalid type.*set.*molecules",
        ):
            topology.add_molecules({create_water(), create_ammonia()})

        with pytest.raises(
            ValueError,
            match=r"Invalid type.*str.*molecules",
        ):
            topology.add_molecules("CC.CCO")

    def test_add_simple_molecule_atom_names(self):
        """Reproduce issue #1927"""
        simple = _SimpleMolecule.from_molecule(Molecule.from_smiles("C"))

        for index, letter in enumerate("BLAHB"):
            simple.atom(index).name = letter

        topology = Topology()
        topology.add_molecule(simple)

        assert topology.atom(0).name == "B"
        assert topology.atom(1).name == "L"
        assert topology.atom(2).name == "A"
        assert topology.atom(3).name == "H"
        assert topology.atom(4).name == "B"

    def test_reinitialization_box_vectors(self):
        topology = Topology()
        assert Topology(topology).box_vectors is None

        topology.box_vectors = [1, 2, 3] * unit.nanometer
        topology_copy = Topology(topology)

        assert (topology.box_vectors == topology_copy.box_vectors).all()

    def test_box_vectors(self):
        """Test the getter and setter for box_vectors"""
        topology = Topology()
        good_box_vectors = unit.Quantity(np.eye(3) * 20, unit.angstrom)
        one_dim_vectors = unit.Quantity(np.ones(3) * 20, unit.angstrom)
        list_vectors = unit.Quantity([20, 20, 20], unit.angstrom)
        list_list_vectors = unit.Quantity([[20, 0, 0], [0, 20, 0], [0, 0, 20]], unit.angstrom)
        bad_shape_vectors = unit.Quantity(np.ones(2) * 20, unit.angstrom)
        bad_units_vectors = unit.Quantity(np.ones(3) * 20, unit.year)
        bad_type_vectors = unit.Quantity(1.0, unit.nanometer)
        unitless_vectors = np.array([10, 20, 30])

        assert topology.box_vectors is None

        for bad_vectors in [
            bad_shape_vectors,
            bad_units_vectors,
            bad_type_vectors,
            unitless_vectors,
        ]:
            with pytest.raises(InvalidBoxVectorsError):
                topology.box_vectors = bad_vectors
            assert topology.box_vectors is None

        for good_vectors in [
            good_box_vectors,
            one_dim_vectors,
            list_vectors,
            list_list_vectors,
        ]:
            topology.box_vectors = good_vectors
            assert (topology.box_vectors == good_vectors * np.eye(3)).all()

    def test_issue_1527(self):
        """Test the error handling of setting box vectors with an OpenMM quantity."""
        topology = Topology()
        topology.box_vectors = np.ones(3) * openmm.unit.nanometer

        assert isinstance(topology.box_vectors, unit.Quantity)

    def test_is_periodic(self):
        """Test the getter and setter for is_periodic"""
        vacuum_top = Topology()
        assert vacuum_top.is_periodic is False

        with pytest.raises(InvalidPeriodicityError):
            vacuum_top.is_periodic = True

        solvent_box = Topology()
        solvent_box.box_vectors = np.eye(3) * 4 * unit.nanometer
        assert solvent_box.is_periodic is True

        with pytest.raises(InvalidPeriodicityError):
            solvent_box.is_periodic = False
        solvent_box.box_vectors = None
        assert solvent_box.is_periodic is False

    def test_from_smiles(self):
        """Test creation of a OpenFF Topology object from a SMILES string"""
        topology = Topology.from_molecules(ethane_from_smiles())

        assert topology.n_molecules == 1
        assert topology.n_unique_molecules == 1
        assert topology.n_atoms == 8
        assert topology.n_bonds == 7
        assert topology.box_vectors is None
        assert len(topology.constrained_atom_pairs.items()) == 0

        topology.add_molecule(ethane_from_smiles())
        assert topology.n_molecules == 2
        assert topology.n_unique_molecules == 1
        assert topology.n_atoms == 16
        assert topology.n_bonds == 14
        assert topology.box_vectors is None
        assert len(topology.constrained_atom_pairs.items()) == 0

    def test_from_smiles_unique_mols(self):
        """Test the addition of two different molecules to a topology"""
        topology = Topology.from_molecules([ethane_from_smiles(), propane_from_smiles()])
        assert topology.n_molecules == 2
        assert topology.n_unique_molecules == 2

    def test_n_atoms(self):
        """Test n_atoms function"""
        topology = Topology()
        assert topology.n_atoms == 0
        assert topology.n_bonds == 0
        topology.add_molecule(ethane_from_smiles())
        assert topology.n_atoms == 8
        assert topology.n_bonds == 7

    def test_get_atom(self):
        """Test Topology.atom function (atom lookup from index)"""
        topology = Topology()
        topology.add_molecule(ethane_from_smiles())

        # Make sure we get 2 carbons and 8 hydrogens
        n_carbons = 0
        n_hydrogens = 0
        for index in range(8):
            if topology.atom(index).atomic_number == 6:
                n_carbons += 1
            if topology.atom(index).atomic_number == 1:
                n_hydrogens += 1
        assert n_carbons == 2
        assert n_hydrogens == 6

        with pytest.raises(ValueError, match=r"must be an int.*'str'"):
            topology.atom("one")

        with pytest.raises(AtomNotInTopologyError):
            topology.atom(-1)

        with pytest.raises(AtomNotInTopologyError):
            topology.atom(8)

    def test_atom_index(self):
        topology = create_ethanol().to_topology()

        for index in range(topology.n_atoms):
            atom = topology.atom(index)
            assert topology.atom_index(atom) == index

        ghost_atom = Atom(atomic_number=1, formal_charge=0, is_aromatic=False)

        with pytest.raises(AtomNotInTopologyError):
            topology.atom_index(ghost_atom)

    def test_molecule_index(self):
        molecules = [Molecule.from_smiles("CCO"), Molecule.from_smiles("O")]

        topology = Topology.from_molecules(molecules)

        for index in range(topology.n_molecules):
            molecule = topology.molecule(index)
            assert topology.molecule_index(molecule) == index

        ghost_molecule = Molecule.from_smiles("N")

        with pytest.raises(MoleculeNotInTopologyError):
            topology.molecule_index(ghost_molecule)

    def test_atom_element_properties(self):
        """
        Test element-like getters of `Atom`. In 0.11.0, Atom.element
        was removed and replaced with Atom.atomic_number and Atom.symbol.
        """
        topology = Topology()
        topology.add_molecule(toluene_from_sdf())

        first_atom = topology.atom(0)
        eighth_atom = topology.atom(7)

        # These atoms are expected to be hydrogen and carbon, respectively
        assert first_atom.symbol == "C"
        assert first_atom.atomic_number == 6
        assert eighth_atom.symbol == "H"
        assert eighth_atom.atomic_number == 1

    def test_get_bond(self):
        """Test Topology.bond function (bond lookup from index)"""
        topology = Topology()
        topology.add_molecule(ethane_from_smiles())
        topology.add_molecule(ethene_from_smiles())

        n_single_bonds = 0
        n_double_bonds = 0
        n_ch_bonds = 0
        n_cc_bonds = 0
        for index in range(12):  # 7 from ethane, 5 from ethene
            bond = topology.bond(index)
            if bond.bond_order == 1:
                n_single_bonds += 1
            if bond.bond_order == 2:
                n_double_bonds += 1
            n_bond_carbons = 0
            n_bond_hydrogens = 0
            for atom in bond.atoms:
                if atom.atomic_number == 6:
                    n_bond_carbons += 1
                if atom.atomic_number == 1:
                    n_bond_hydrogens += 1
            if n_bond_carbons == 2:
                n_cc_bonds += 1
            if n_bond_carbons == 1 and n_bond_hydrogens == 1:
                n_ch_bonds += 1

        assert n_single_bonds == 11
        assert n_double_bonds == 1
        assert n_cc_bonds == 2
        assert n_ch_bonds == 10

        with pytest.raises(ValueError, match=r"must be an int.*'str'"):
            topology.bond("one")

        with pytest.raises(BondNotInTopologyError, match="No bond with index -1"):
            topology.bond(-1)

        with pytest.raises(BondNotInTopologyError, match="No bond with index 12"):
            topology.bond(12)

    def test_angles(self):
        """Topology.angles should return image angles of all topology molecules."""
        molecule1 = ethane_from_smiles()
        molecule2 = propane_from_smiles()

        # Create topology.
        topology = Topology()
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule2)

        # The topology should have the correct number of angles.
        topology_angles = list(topology.angles)
        assert len(topology_angles) == topology.n_angles
        assert topology.n_angles == 2 * molecule1.n_angles + molecule2.n_angles

        # Check that the topology angles are the correct ones.
        mol_angle_atoms1 = list(molecule1.angles)
        mol_angle_atoms2 = list(molecule2.angles)
        top_angle_atoms1 = [tuple(a for a in atoms) for atoms in topology_angles[: molecule1.n_angles]]
        top_angle_atoms2 = [
            tuple(a for a in atoms) for atoms in topology_angles[molecule1.n_angles : 2 * molecule1.n_angles]
        ]
        top_angle_atoms3 = [tuple(a for a in atoms) for atoms in topology_angles[2 * molecule1.n_angles :]]

        assert_tuple_of_atoms_equal(top_angle_atoms1, mol_angle_atoms1)
        assert_tuple_of_atoms_equal(top_angle_atoms2, mol_angle_atoms1)
        assert_tuple_of_atoms_equal(top_angle_atoms3, mol_angle_atoms2)

    def test_propers(self):
        """Topology.propers should return image propers torsions of all topology molecules."""
        molecule1 = ethane_from_smiles()
        molecule2 = propane_from_smiles()

        # Create topology.
        topology = Topology()
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule2)

        # The topology should have the correct number of propers.
        topology_propers = list(topology.propers)
        assert len(topology_propers) == topology.n_propers
        assert topology.n_propers == 2 * molecule1.n_propers + molecule2.n_propers

        # Check that the topology propers are the correct ones.
        mol_proper_atoms1 = list(molecule1.propers)
        mol_proper_atoms2 = list(molecule2.propers)
        top_proper_atoms1 = [tuple(a for a in atoms) for atoms in topology_propers[: molecule1.n_propers]]
        top_proper_atoms2 = [
            tuple(a for a in atoms) for atoms in topology_propers[molecule1.n_propers : 2 * molecule1.n_propers]
        ]
        top_proper_atoms3 = [tuple(a for a in atoms) for atoms in topology_propers[2 * molecule1.n_propers :]]

        assert_tuple_of_atoms_equal(top_proper_atoms1, mol_proper_atoms1)
        assert_tuple_of_atoms_equal(top_proper_atoms2, mol_proper_atoms1)
        assert_tuple_of_atoms_equal(top_proper_atoms3, mol_proper_atoms2)

    def test_impropers(self):
        """Topology.impropers should return image impropers torsions of all topology molecules."""
        molecule1 = ethane_from_smiles()
        molecule2 = propane_from_smiles()

        # Create topology.
        topology = Topology()
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule1)
        topology.add_molecule(molecule2)

        # The topology should have the correct number of impropers.
        topology_impropers = list(topology.impropers)
        assert len(topology_impropers) == topology.n_impropers
        assert topology.n_impropers == 2 * molecule1.n_impropers + molecule2.n_impropers

        # Check that the topology impropers are the correct ones.
        mol_improper_atoms1 = list(molecule1.impropers)
        mol_improper_atoms2 = list(molecule2.impropers)
        top_improper_atoms1 = [tuple(a for a in atoms) for atoms in topology_impropers[: molecule1.n_impropers]]
        top_improper_atoms2 = [
            tuple(a for a in atoms) for atoms in topology_impropers[molecule1.n_impropers : 2 * molecule1.n_impropers]
        ]
        top_improper_atoms3 = [tuple(a for a in atoms) for atoms in topology_impropers[2 * molecule1.n_impropers :]]

        assert_tuple_of_atoms_equal(top_improper_atoms1, mol_improper_atoms1, transformed_dict_cls=ImproperDict)
        assert_tuple_of_atoms_equal(top_improper_atoms2, mol_improper_atoms1, transformed_dict_cls=ImproperDict)
        assert_tuple_of_atoms_equal(top_improper_atoms3, mol_improper_atoms2, transformed_dict_cls=ImproperDict)

    def test_pruned_impropers(self):
        """Test {smirnoff|amber}_impropers from the Topology API"""
        top = Topology.from_molecules([Molecule.from_smiles(smi) for smi in ["N", "C=C"]])

        assert len([*top.smirnoff_impropers]) == 18
        assert len([*top.amber_impropers]) == 18

        # Order not guaranteed, so cannot zip and compare directly
        for smirnoff_imp in top.smirnoff_impropers:
            # Convert SMIRNOFF-style improper into AMBER-style
            mod_imp = (
                smirnoff_imp[1],
                smirnoff_imp[0],
                smirnoff_imp[2],
                smirnoff_imp[3],
            )
            assert mod_imp in top.amber_impropers

    # test_two_of_same_molecule
    # test_two_different_molecules
    # test_get_molecule
    # test_is_bonded
    # TODO: Test serialization

    def test_from_openmm(self):
        """Test creation of an OpenFF Topology object from an OpenMM Topology and component molecules"""
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/packmol_boxes/cyclohexane_ethanol_0.4_0.6.pdb"))

        with pytest.raises(MissingUniqueMoleculesError, match="requires a list of Molecule objects"):
            Topology.from_openmm(pdbfile.topology)

        molecules = [create_ethanol(), create_cyclohexane()]

        topology = Topology.from_openmm(
            pdbfile.topology,
            unique_molecules=molecules,
            positions=pdbfile.positions,
        )
        assert topology.n_molecules == 239
        assert topology.n_unique_molecules == 2
        assert np.all(topology.get_positions() == from_openmm(pdbfile.positions))
        # Ensure that hierarchy iterators are initialized
        assert all(all([molecule.residues, molecule.chains]) for molecule in topology.molecules)
        for omm_atom, off_atom in zip(pdbfile.topology.atoms(), topology.atoms):
            assert omm_atom.name == off_atom.name

    def test_from_openmm_virtual_sites(self, opc):
        water = Molecule.from_mapped_smiles("[O:1]([H:2])[H:3]")

        openmm_topology = opc.create_interchange([water]).to_openmm_topology()

        with pytest.raises(
            VirtualSitesUnsupportedError,
            match=r"Atom <Atom 3 .*EP.*a virtual site",
        ):
            Topology.from_openmm(
                openmm_topology,
                unique_molecules=[water],
            )

    def test_from_openmm_missing_reference(self):
        """Test creation of an OpenFF Topology object from an OpenMM Topology when missing a unique molecule"""
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/packmol_boxes/cyclohexane_ethanol_0.4_0.6.pdb"))

        molecules = [create_ethanol()]
        with pytest.raises(ValueError, match="No match found for molecule C6H12"):
            Topology.from_openmm(pdbfile.topology, unique_molecules=molecules)

    def test_from_openmm_missing_conect(self):
        """
        Test creation of an OpenFF Topology object from an OpenMM Topology
        when the origin PDB lacks CONECT records
        """
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/test_systems/1_ethanol_no_conect.pdb"))

        molecules = []
        molecules.append(Molecule.from_smiles("CCO"))
        with pytest.raises(
            ValueError,
            match=r"No match found for molecule C. This would be a "
            r"very unusual molecule to try and parameterize, "
            r"and it is likely that the data source it was "
            r"read from does not contain connectivity "
            r"information. If this molecule is coming from "
            r"PDB, please ensure that the file contains CONECT "
            r"records.",
        ):
            Topology.from_openmm(pdbfile.topology, unique_molecules=molecules)

    def test_to_from_openmm(self):
        """Test a round-trip OpenFF -> OpenMM -> OpenFF Topology."""
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")
        benzene = Molecule.from_smiles("c1ccccc1")
        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])

        # Convert to OpenMM Topology.
        omm_topology = off_topology.to_openmm()

        # Check that bond orders are preserved.
        n_double_bonds = sum([b.order == 2 for b in omm_topology.bonds()])
        n_aromatic_bonds = sum([b.type is openmm.app.Aromatic for b in omm_topology.bonds()])
        assert n_double_bonds == 6
        assert n_aromatic_bonds == 12

        # Check that there is one residue and chain for each molecule.
        assert omm_topology.getNumResidues() == 3
        assert omm_topology.getNumChains() == 3

        # Convert back to OpenFF Topology.
        off_topology_copy = Topology.from_openmm(omm_topology, unique_molecules=[ethanol, benzene])

        # The round-trip OpenFF Topology is identical to the original.
        # The reference molecules are the same.
        assert off_topology.n_molecules == off_topology_copy.n_molecules
        assert off_topology.n_unique_molecules == off_topology_copy.n_unique_molecules
        molecules_copy = list(off_topology_copy.molecules)
        for mol_idx, mol in enumerate(off_topology.molecules):
            assert mol == molecules_copy[mol_idx]

        # The number of topology molecules is the same.
        assert off_topology.n_molecules == off_topology_copy.n_molecules

        # Check atoms.
        assert off_topology.n_atoms == off_topology_copy.n_atoms
        for atom_idx, atom in enumerate(off_topology.atoms):
            atom_copy = off_topology_copy.atom(atom_idx)
            assert atom.atomic_number == atom_copy.atomic_number

        # Check bonds.
        for bond in off_topology.bonds:
            bond_copy = off_topology_copy.get_bond_between(
                off_topology.atom_index(bond.atoms[0]),
                off_topology.atom_index(bond.atoms[1]),
            )
            bond_atoms = [a.atomic_number for a in bond.atoms]
            bond_atoms_copy = [a.atomic_number for a in bond_copy.atoms]
            assert bond_atoms == bond_atoms_copy
            assert bond.bond_order == bond_copy.bond_order
            assert bond.is_aromatic == bond_copy.is_aromatic

    def test_to_from_openmm_hierarchy_metadata(self):
        """
        Test roundtripping to/from ``OpenEyeToolkitWrapper`` for molecules with PDB hierarchy metadata
        """
        top = topology_with_metadata()
        omm_top = top.to_openmm()

        # Make a list of the unique molecules in the topology for the return from roundtripping to OpenMM
        unique_mols = []
        for mol in top.molecules:
            if mol.to_smiles() not in [m.to_smiles() for m in unique_mols]:
                unique_mols.append(mol)

        roundtrip_top = Topology.from_openmm(omm_top, unique_molecules=unique_mols)

        # Check OMM Atom
        for orig_atom, omm_atom in zip(top.atoms, omm_top.atoms()):
            if "residue_name" in orig_atom.metadata:
                assert orig_atom.metadata["residue_name"] == omm_atom.residue.name
            else:
                assert omm_atom.residue.name == "UNK"

            if "residue_number" in orig_atom.metadata:
                assert orig_atom.metadata["residue_number"] == int(omm_atom.residue.id)
            else:
                assert omm_atom.residue.id == "0"

            if "insertion_code" in orig_atom.metadata:
                assert orig_atom.metadata["insertion_code"] == omm_atom.residue.insertionCode
            else:
                assert omm_atom.residue.insertionCode == " "

            if "chain_id" in orig_atom.metadata:
                assert orig_atom.metadata["chain_id"] == omm_atom.residue.chain.id
            else:
                assert omm_atom.residue.chain.id == "X"

        # Check roundtripped OFFMol
        for orig_atom, roundtrip_atom in zip(top.atoms, roundtrip_top.atoms):
            if "residue_name" in orig_atom.metadata:
                original = orig_atom.metadata["residue_name"]
                roundtrip = roundtrip_atom.metadata["residue_name"]
                assert original == roundtrip
            else:
                assert roundtrip_atom.metadata["residue_name"] == "UNK"

            if "residue_number" in orig_atom.metadata:
                original = orig_atom.metadata["residue_number"]
                roundtrip = roundtrip_atom.metadata["residue_number"]
                assert original == roundtrip
            else:
                assert roundtrip_atom.metadata["residue_number"] == "0"

            if "insertion_code" in orig_atom.metadata:
                original = orig_atom.metadata["insertion_code"]
                roundtrip = roundtrip_atom.metadata["insertion_code"]
                assert original == roundtrip
            else:
                assert roundtrip_atom.metadata["insertion_code"] == " "

            if "chain_id" in orig_atom.metadata:
                original = orig_atom.metadata["chain_id"]
                roundtrip = roundtrip_atom.metadata["chain_id"]
                assert original == roundtrip
            else:
                assert roundtrip_atom.metadata["chain_id"] == "X"

    @requires_rdkit
    def test_from_to_openmm_hierarchy_metadata(self):
        """Reproduce issue #1953"""
        import openmm.app

        openmm_topology = openmm.app.PDBFile(get_data_file_path("proteins/MainChain_ALA_ALA.pdb")).topology
        openff_molecule = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb")).molecule(0)

        roundtripped = Topology.from_openmm(
            openmm_topology,
            unique_molecules=[openff_molecule],
        ).to_openmm()

        assert {type(residue.id) for residue in roundtripped.residues()} == {str}, (
            "type mistmatch in residue id in OpenMM residues"
        )

    @requires_rdkit
    def test_from_pdb(self):
        with pytest.raises(UnassignedChemistryInPDBError) as exc_info:
            Topology.from_pdb(get_data_file_path("proteins/5tbm_complex_solv.pdb"))
        # Make sure that the error message above doesn't contain the "multiple chains" hint
        assert "input has multiple chain identifiers" not in exc_info.value.args[0].join("")

        ligand = Molecule.from_file(get_data_file_path("molecules/PT2385.sdf"))
        stereoisomer1 = Molecule.from_smiles("[C@H](Cl)(F)/C=C/F")
        stereoisomer2 = Molecule.from_smiles(r"[C@@H](Cl)(F)/C=C\F")

        top = Topology.from_pdb(
            get_data_file_path("proteins/5tbm_complex_solv.pdb"),
            unique_molecules=[
                ligand,
                Molecule.from_smiles("[H]S[H]"),
                # Unlike bond order and formal charge, the stereo is
                # assigned by 3D geometry, so providing stereoisomer1 should allow
                # us to load stereoisomers 1 and 2 correctly
                stereoisomer1,
            ],
        )

        assert top.box_vectors is None

        res_iter = top.hierarchy_iterator("residues")
        assert len([*res_iter]) == 130
        chain_iter = top.hierarchy_iterator("chains")
        assert len([*chain_iter]) == 19

        assert top.molecule(1).is_isomorphic_with(ligand)
        water = Molecule.from_smiles("O")
        assert top.molecule(2).is_isomorphic_with(water)
        assert top.molecule(3).is_isomorphic_with(water)
        assert top.molecule(4).is_isomorphic_with(water)
        assert top.molecule(5).is_isomorphic_with(water)

        # Ensure the stereo twins were loaded correctly
        assert top.molecule(6).is_isomorphic_with(stereoisomer1)
        assert not (top.molecule(6).is_isomorphic_with(stereoisomer2))
        assert top.molecule(7).is_isomorphic_with(stereoisomer2)
        assert not (top.molecule(7).is_isomorphic_with(stereoisomer1))

        # Test loading monoatomic ions added by pdbfixer
        cl_minus = Molecule.from_smiles("[Cl-]")
        assert top.molecule(8).is_isomorphic_with(cl_minus)
        assert top.molecule(9).is_isomorphic_with(cl_minus)

        na_plus = Molecule.from_smiles("[Na+]")
        assert top.molecule(10).is_isomorphic_with(na_plus)
        assert top.molecule(11).is_isomorphic_with(na_plus)

        # Test loading monoatomic ions added as SMILES
        assert top.molecule(12).is_isomorphic_with(Molecule.from_smiles("[Li+]"))
        assert top.molecule(13).is_isomorphic_with(Molecule.from_smiles("[K+]"))
        assert top.molecule(14).is_isomorphic_with(Molecule.from_smiles("[Rb+]"))
        assert top.molecule(15).is_isomorphic_with(Molecule.from_smiles("[Cs+]"))
        assert top.molecule(16).is_isomorphic_with(Molecule.from_smiles("[F-]"))
        assert top.molecule(17).is_isomorphic_with(Molecule.from_smiles("[Br-]"))
        assert top.molecule(18).is_isomorphic_with(Molecule.from_smiles("[I-]"))

    @requires_rdkit
    def test_from_pdb_input_types(self):
        import openmm.app

        protein_path = get_data_file_path("proteins/ace-ala-nh2.pdb")

        Topology.from_pdb(protein_path)

        Topology.from_pdb(Path(protein_path))

        with open(protein_path) as f:
            Topology.from_pdb(f)

        pdb_string = Path(protein_path).read_text()
        with StringIO(pdb_string) as f:
            Topology.from_pdb(f)

        with pytest.raises(ValueError, match=r"Unexpected type.*PDBFile"):
            Topology.from_pdb(openmm.app.PDBFile(protein_path))

    @requires_rdkit
    def test_from_pdb_two_polymers_metadata(self):
        """Test that a PDB with two capped polymers is loaded correctly"""
        top = Topology.from_pdb(get_data_file_path("proteins/TwoMol_SER_CYS.pdb"))
        assert top.molecule(0).is_isomorphic_with(
            Molecule.from_smiles(
                "[H][O][C]([H])([H])[C@@]([H])([C](=[O])[N]([H])[C]([H])([H])[H])[N]([H])[C](=[O])[C]([H])([H])[H]"
            )
        )
        assert top.molecule(1).is_isomorphic_with(
            Molecule.from_smiles(
                "[H][S][C]([H])([H])[C@@]([H])([C](=[O])[N]([H])[C]([H])([H])[H])[N]([H])[C](=[O])[C]([H])([H])[H]"
            )
        )

        expected_residues = (
            (6, ("A", "1", " ", "ACE")),
            (11, ("A", "2", " ", "SER")),
            (6, ("A", "3", " ", "NME")),
            (6, ("B", "1", " ", "ACE")),
            (11, ("B", "2", " ", "CYS")),
            (6, ("B", "3", " ", "NME")),
        )
        res_iter = top.hierarchy_iterator("residues")
        for (n_atoms, identifier), residue in zip(expected_residues, res_iter):
            assert residue.n_atoms == n_atoms
            assert residue.identifier == identifier

        assert ((abs(top.box_vectors - (np.eye(3, 3) * 48 * unit.angstrom)) / unit.angstrom) < 1e-10).all()

    @requires_rdkit
    def test_from_pdb_overlapping_unique_mols(self):
        """Test that even overlapping unique molecules can be loaded using from_pdb"""
        po4 = Molecule.from_smiles("P(=O)([O-])([O-])([O-])")
        phenylphosphate = Molecule.from_smiles("c1ccccc1OP(=O)([O-1])([O-1])")

        # Load the topology with po4 listed as the first unique mol
        top1 = Topology.from_pdb(
            get_data_file_path("molecules/po4_phenylphosphate.pdb"),
            unique_molecules=[po4, phenylphosphate],
        )
        assert po4.is_isomorphic_with(top1.molecule(0))
        assert phenylphosphate.is_isomorphic_with(top1.molecule(1))

        # Load the topology with phenylphosphate listed as the first unique mol
        top2 = Topology.from_pdb(
            get_data_file_path("molecules/po4_phenylphosphate.pdb"),
            unique_molecules=[phenylphosphate, po4],
        )
        assert po4.is_isomorphic_with(top2.molecule(0))
        assert phenylphosphate.is_isomorphic_with(top2.molecule(1))

    @requires_rdkit
    def test_from_pdb_unique_mol_ammonium(self):
        """
        Test that Topology.from_pdb can load ammonium unique mol.
        See https://github.com/openforcefield/openff-toolkit/issues/2051
        """
        nh4 = Molecule.from_smiles("[NH4+]")
        offtop = Topology.from_pdb(get_data_file_path("molecules/nh4.pdb"), unique_molecules=[nh4])
        assert nh4.is_isomorphic_with(offtop.molecule(0))

    @requires_rdkit
    def test_from_pdb_additional_substructures(self):
        """Test that the _additional_substructures arg is wired up correctly"""
        with pytest.raises(UnassignedChemistryInPDBError):
            Topology.from_pdb(get_data_file_path("proteins/ace-ZZZ-gly-nme.pdb"))

        # Make unnatural AA
        # TODO: Should this be able to support defined stereo?
        mol = Molecule.from_smiles("N[CH]([CH](C)O[P@](=O)(OCNCO)[O-])C(=O)", allow_undefined_stereo=True)
        # Get the indices of an N term and C term hydrogen for removal
        leaving_atoms = mol.chemical_environment_matches("[H:1]N([H])CC(=O)[H:2]")[0]

        # Label the atoms with whether they're leaving
        for atom in mol.atoms:
            if atom.molecule_atom_index not in leaving_atoms:
                atom.metadata["substructure_atom"] = True
            else:
                atom.metadata["substructure_atom"] = False

        top = Topology.from_pdb(
            get_data_file_path("proteins/ace-ZZZ-gly-nme.pdb"),
            _additional_substructures=[mol],
        )

        expected_mol = Molecule.from_file(get_data_file_path("proteins/ace-ZZZ-gly-nme.sdf"))
        assert top.molecule(0).is_isomorphic_with(expected_mol, atom_stereochemistry_matching=False)

    @requires_rdkit
    def test_from_pdb_molecule_atom_ordering_noncontiguous(self):
        """
        Test that from_pdb correctly raises an error when the PDB atom ordering has atoms
        in the same molecule on noncontiguous lines.
        See https://github.com/openforcefield/openff-toolkit/issues/2093
        """
        with pytest.raises(
            PDBMoleculeHasNoncontiguousAtomIndicesError, match="Atom indices 23 and 48 are in molecule 0"
        ):
            Topology.from_pdb(get_data_file_path("proteins/split_chain.pdb"))

        # Ensure that following the prior error message's advice and naively reordering the PDB lines works
        top = Topology.from_pdb(get_data_file_path("proteins/split_chain_reordered.pdb"))

        # Check for sanity by ensuring that no bonds have unreasonable geometry
        for mol in top.molecules:
            for bond in mol.bonds:
                length = np.linalg.norm(mol.conformers[0][bond.atom1_index] - mol.conformers[0][bond.atom2_index])
                assert 0.4 < length.m_as(unit.angstrom) < 2.5

    @requires_pkg("mdtraj")
    def test_from_mdtraj(self):
        """Test construction of an OpenFF Topology from an MDTraj Topology object"""
        import mdtraj as md

        pdb_path = get_data_file_path("systems/test_systems/1_cyclohexane_1_ethanol.pdb")
        trj = md.load(pdb_path)

        with pytest.raises(MissingUniqueMoleculesError, match="requires a list of Molecule objects"):
            Topology.from_mdtraj(trj.top)

        unique_molecules = [Molecule.from_smiles(mol_name) for mol_name in ["C1CCCCC1", "CCO"]]
        top = Topology.from_mdtraj(trj.top, unique_molecules=unique_molecules)

        assert top.n_molecules == 2
        assert top.n_bonds == 26

    @requires_rdkit
    def test_to_file_units_check(self):
        """
        Checks that writing a PDB file with different coordinate representations results in the same output.
        - Angstrom "openff units" (default behavior if using Molecule.conformers[0])
        - nanometer "openff units"
        - unitless NumPy array
        - converted OpenMM quantity
        """
        topology = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        )
        positions_angstrom = topology.get_positions().to("angstrom")

        def _check_file(topology, coordinates):
            # Write the molecule to PDB and ensure that the X coordinate of the first atom is 10.172
            count = 1
            with tempfile.NamedTemporaryFile(suffix=".pdb") as iofile:
                topology.to_file(iofile.name, coordinates)
                data = open(iofile.name).readlines()
                for line in data:
                    if line.startswith("HETATM") and count == 1:
                        count = count + 1
                        coord = line.split()[-6]
            assert coord == "10.172"

        _check_file(topology, coordinates=positions_angstrom)
        _check_file(topology, coordinates=positions_angstrom.to(unit.nanometer))
        _check_file(topology, coordinates=positions_angstrom.m)
        _check_file(topology, coordinates=positions_angstrom.to_openmm())

        with pytest.raises(ValueError, match=r"Could not process.*list.*"):
            _check_file(topology, coordinates=positions_angstrom.m.tolist())

    @requires_rdkit
    def test_to_file_fileformat_lettercase(self):
        """
        Checks if fileformat specifier is indpendent of upper/lowercase
        """
        topology = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        )
        positions = topology.get_positions().to("angstrom")

        count = 1
        with tempfile.NamedTemporaryFile(suffix=".pdb") as iofile:
            topology.to_file(iofile.name, positions, file_format="pDb")
            data = open(iofile.name).readlines()
            for line in data:
                if line.startswith("HETATM") and count == 1:
                    count = count + 1
                    coord = line.split()[-6]
        assert coord == "10.172"

    @requires_rdkit
    def test_to_file_fileformat_invalid(self):
        """
        Checks for invalid file format
        """
        topology = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        )
        positions = topology.get_positions().to("angstrom")

        fname = "ethanol_file.pdb"
        with pytest.raises(NotImplementedError):
            topology.to_file(fname, positions, file_format="AbC")

    def test_to_file_no_molecules(self):
        """
        Checks if Topology.to_file() writes a file with no topology and no coordinates
        """
        topology = Topology()
        lines = []
        with tempfile.NamedTemporaryFile(suffix=".pdb") as iofile:
            topology.to_file(iofile.name, [] * unit.nanometer)
            data = open(iofile.name).readlines()
            for line in data:
                lines.append(line.split())
        assert lines[1] == ["END"]

    @requires_rdkit
    def test_to_file_multi_molecule_different_order(self):
        """
        Checks for the following if Topology.to_write maintains the order of atoms
         for the same molecule with different indexing
        """
        topology = Topology()
        topology.add_molecule(create_ethanol())
        topology.add_molecule(create_reversed_ethanol())
        mol = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        ).molecule(0)
        positions = mol.conformers[0]
        # Make up coordinates for the second ethanol by translating the first by 10 angstroms (note that this will
        # still be a gibberish conformation, since the atom order in the second molecule is different)
        positions = np.concatenate([positions, positions + 10.0 * unit.angstrom])
        element_order = []

        with tempfile.NamedTemporaryFile(suffix=".pdb") as iofile:
            topology.to_file(iofile.name, positions)
            data = open(iofile.name).readlines()
            for line in data:
                if line.startswith("HETATM"):
                    element_order.append(line.strip()[-1])
        assert element_order == [
            "C",
            "C",
            "O",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "O",
            "C",
            "C",
        ]

    @requires_rdkit
    def test_to_file_object(self):
        """
        Checks that a file-like object can be written to (vs a path or str)
        """
        topology = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        )
        positions = topology.get_positions()

        # Check a file-like wrapper around a str
        with StringIO() as iofile:
            topology.to_file(iofile, positions)
            data1 = [line + "\n" for line in iofile.getvalue().splitlines()]

        # Check an actual real file object
        with tempfile.NamedTemporaryFile(mode="w+", suffix=".pdb") as iofile:
            topology.to_file(iofile, positions)
            iofile.seek(0)
            data2 = iofile.readlines()

        # Do it the old fashioned way for comparison
        with tempfile.NamedTemporaryFile(mode="w+", suffix=".pdb") as iofile:
            topology.to_file(iofile.name, positions)
            data3 = iofile.readlines()

        assert data1 == data3
        assert data2 == data3

    @requires_rdkit
    def test_to_file_automatic_positions(self):
        """
        Checks that to_file can take positions from the topology
        """
        topology = Topology.from_pdb(
            get_data_file_path("systems/test_systems/1_ethanol.pdb"), unique_molecules=[Molecule.from_smiles("CCO")]
        )

        count = 1
        with StringIO() as iofile:
            topology.to_file(iofile)
            data = iofile.getvalue().splitlines()
            for line in data:
                if line.startswith("HETATM") and count == 1:
                    count = count + 1
                    coord = line.split()[-6]
        assert coord == "10.172"

    @requires_rdkit
    def test_to_file_ensure_uniqueness_true(self):
        """
        Checks that ensure_unique_atom_names=True provides per-molecule unique atom names
        """
        topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        with StringIO() as iofile:
            topology.to_file(iofile, ensure_unique_atom_names=True)
            data = iofile.getvalue().splitlines()

        atom_names = []
        for line in data:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_name = line[12:16].strip()
                atom_names.append(atom_name)
        assert len(atom_names) == len(set(atom_names))

    @requires_rdkit
    def test_to_file_ensure_uniqueness_false(self):
        """
        Checks that ensure_unique_atom_names=False preserves atom names
        """
        topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        atom_names = set([atom.name for atom in topology.atoms])
        assert None not in atom_names, "All input atoms must be named"

        with StringIO() as iofile:
            topology.to_file(iofile, ensure_unique_atom_names=False)
            data = iofile.getvalue().splitlines()

        for line in data:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_name = line[12:16].strip()
                assert atom_name in atom_names

    @requires_rdkit
    def test_to_file_ensure_uniqueness_residues(self):
        """
        Checks that ensure_unique_atom_names="residues" provides per-residue unique atom names
        """
        topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        with StringIO() as iofile:
            topology.to_file(iofile, ensure_unique_atom_names="residues")
            data = iofile.getvalue().splitlines()

        residues = defaultdict(list)
        for line in data:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_name = line[12:16].strip()
                res_name = line[17:20].strip()
                res_number = line[22:26].strip()
                res_icode = line[26].strip()
                residues[(res_name, res_number, res_icode)].append(atom_name)

        for residue_atom_names in residues.values():
            assert len(residue_atom_names) == len(set(residue_atom_names))

    @requires_openeye
    def test_from_openmm_duplicate_unique_mol(self):
        """
        Check that a DuplicateUniqueMoleculeError is raised if we try to pass in two indistinguishably unique mols
        """
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/packmol_boxes/cyclohexane_ethanol_0.4_0.6.pdb"))
        molecules = [
            Molecule.from_file(get_data_file_path(name))
            for name in (
                "molecules/ethanol.mol2",
                "molecules/ethanol_reordered.mol2",
                "molecules/cyclohexane.mol2",
            )
        ]
        with pytest.raises(DuplicateUniqueMoleculeError):
            Topology.from_openmm(pdbfile.topology, unique_molecules=molecules)

    @pytest.mark.skip
    def test_from_openmm_distinguish_using_stereochemistry(self):
        """Test creation of an OpenFF Topology object from an OpenMM topology with stereoisomers"""
        # From Jeff: The graph representation created from OMM molecules during the matching
        # process doesn't encode stereochemistry.
        raise NotImplementedError

    @pytest.mark.parametrize("ensure_unique_atom_names", [True, "residues", "chains"])
    def test_to_openmm_assign_unique_atom_names(self, ensure_unique_atom_names):
        """
        Ensure that OFF topologies with no pre-existing atom names have unique
        atom names applied when being converted to openmm
        """
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")
        benzene = Molecule.from_smiles("c1ccccc1")
        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])

        # This test uses molecules with no hierarchy schemes, so the parametrized
        # ensure_unique_atom_names values should behave identically.
        assert not any([mol._hierarchy_schemes for mol in off_topology.molecules]), "Test assumes no hierarchy schemes"

        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=ensure_unique_atom_names)
        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)
        # There should be 6 unique Cs, 6 unique Hs, and 1 unique O, for a total of 13 unique atom names
        assert len(atom_names) == 13

    @pytest.mark.parametrize("ensure_unique_atom_names", [True, "residues", "chains"])
    def test_to_openmm_assign_some_unique_atom_names(self, ensure_unique_atom_names):
        """
        Ensure that OFF topologies with some pre-existing atom names have unique
        atom names applied to the other atoms when being converted to openmm
        """
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")
        for atom in ethanol.atoms:
            atom.name = f"AT{atom.molecule_atom_index}"
        benzene = Molecule.from_smiles("c1ccccc1")
        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])

        # This test uses molecules with no hierarchy schemes, so the parametrized
        # ensure_unique_atom_names values should behave identically.
        assert not any([mol._hierarchy_schemes for mol in off_topology.molecules]), "Test assumes no hierarchy schemes"

        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=ensure_unique_atom_names)
        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)
        # There should be 9 "ATOM#"-labeled atoms, 6 unique Cs, and 6 unique Hs,
        # for a total of 21 unique atom names
        assert len(atom_names) == 21

    @pytest.mark.parametrize("ensure_unique_atom_names", [True, "residues", "chains"])
    def test_to_openmm_assign_unique_atom_names_some_duplicates(self, ensure_unique_atom_names):
        """
        Ensure that OFF topologies where some molecules have invalid/duplicate
        atom names have unique atom names applied while the other molecules are unaffected.
        """
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")

        # Assign duplicate atom names in ethanol (two AT0s)
        ethanol_atom_names_with_duplicates = [f"AT{i}" for i in range(ethanol.n_atoms)]
        ethanol_atom_names_with_duplicates[1] = "AT0"
        for atom, atom_name in zip(ethanol.atoms, ethanol_atom_names_with_duplicates):
            atom.name = atom_name

        # Assign unique atom names in benzene
        benzene = Molecule.from_smiles("c1ccccc1")
        benzene_atom_names = [f"AT{i}" for i in range(benzene.n_atoms)]
        for atom, atom_name in zip(benzene.atoms, benzene_atom_names):
            atom.name = atom_name

        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])

        # This test uses molecules with no hierarchy schemes, so the parametrized
        # ensure_unique_atom_names values should behave identically.
        assert not any([mol._hierarchy_schemes for mol in off_topology.molecules]), "Test assumes no hierarchy schemes"

        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=ensure_unique_atom_names)
        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)

        # There should be  12 "AT#"-labeled atoms (from benzene), 2 unique Cs,
        # 1 unique O, and 6 unique Hs, for a total of 21 unique atom names
        assert len(atom_names) == 21

    def test_to_openmm_do_not_assign_unique_atom_names(self):
        """
        Test disabling unique atom name assignment in Topology.to_openmm
        """
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")
        for atom in ethanol.atoms:
            atom.name = "eth_test"
        benzene = Molecule.from_smiles("c1ccccc1")
        benzene.atoms[0].name = "bzn_test"
        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])
        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=False)
        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)
        # There should be 9 atom named "eth_test", 1 atom named "bzn_test",
        # and 12 atoms named "", for a total of 3 unique atom names
        assert len(atom_names) == 3

    @requires_rdkit
    @pytest.mark.parametrize("explicit_arg", [True, False])
    def test_to_openmm_preserve_per_residue_unique_atom_names(self, explicit_arg):
        """
        Test that to_openmm preserves atom names that are unique per-residue by default
        """
        # Create a topology from a capped dialanine
        off_topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        # Assert the test's assumptions
        _ace, ala1, ala2, _nme = off_topology.hierarchy_iterator("residues")
        assert [a.name for a in ala1.atoms] == [a.name for a in ala2.atoms], (
            "Test assumes both alanines have same atom names"
        )

        for res in off_topology.hierarchy_iterator("residues"):
            res_atomnames = [atom.name for atom in res.atoms]
            assert len(set(res_atomnames)) == len(res_atomnames), (
                f"Test assumes atom names are already unique per-residue in {res}"
            )

        # Record the initial atom names
        init_atomnames = [str(atom.name) for atom in off_topology.atoms]

        # Perform the test
        if explicit_arg:
            omm_topology = off_topology.to_openmm(ensure_unique_atom_names="residues")
        else:
            omm_topology = off_topology.to_openmm()

        # Check that the atom names were preserved
        final_atomnames = [str(atom.name) for atom in omm_topology.atoms()]
        assert final_atomnames == init_atomnames

    @requires_rdkit
    @pytest.mark.parametrize("explicit_arg", [True, False])
    def test_to_openmm_generate_per_residue_unique_atom_names(self, explicit_arg):
        """
        Test that to_openmm preserves atom names that are unique per-residue by default
        """
        # Create a topology from a capped dialanine
        off_topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        # Remove atom names from some residues, make others have duplicate atom names
        ace, ala1, ala2, nme = off_topology.hierarchy_iterator("residues")
        for atom in ace.atoms:
            atom._name = None
        for atom in ala1.atoms:
            atom.name = ""
        for atom in ala2.atoms:
            atom.name = "ATX2"
        for atom in nme.atoms:
            if atom.name == "H2":
                atom.name = "H1"
                break

        # Assert assumptions
        for res in off_topology.hierarchy_iterator("residues"):
            res_atomnames = [atom.name for atom in res.atoms]
            assert len(set(res_atomnames)) != len(res_atomnames), (
                f"Test assumes atom names are not unique per-residue in {res}"
            )
        assert off_topology.n_atoms == 32, "Test assumes topology has 32 atoms"

        # Perform the test
        if explicit_arg:
            omm_topology = off_topology.to_openmm(ensure_unique_atom_names="residues")
        else:
            omm_topology = off_topology.to_openmm()

        # Check that the atom names are now unique per-residue but not per-molecule
        for res in omm_topology.residues():
            res_atomnames = [atom.name for atom in res.atoms()]
            assert len(set(res_atomnames)) == len(res_atomnames), f"Final atom names are not unique in residue {res}"

        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)
        assert len(atom_names) < 32, "There should be duplicate atom names in this output topology"

    @requires_rdkit
    @pytest.mark.parametrize("ensure_unique_atom_names", ["chains", True])
    def test_to_openmm_generate_per_molecule_unique_atom_names_with_residues(self, ensure_unique_atom_names):
        """
        Test that to_openmm preserves atom names that are unique per-residue by default
        """
        # Create a topology from a capped dialanine
        off_topology = Topology.from_pdb(get_data_file_path("proteins/MainChain_ALA_ALA.pdb"))

        # Remove atom names from some residues, make others have duplicate atom names
        ace, ala1, ala2, nme = off_topology.hierarchy_iterator("residues")
        for atom in ace.atoms:
            atom._name = None
        for atom in ala1.atoms:
            atom.name = ""
        for atom in ala2.atoms:
            atom.name = "ATX2"
        for atom in nme.atoms:
            if atom.name == "H2":
                atom.name = "H1"
                break

        # Assert assumptions
        for res in off_topology.hierarchy_iterator("residues"):
            res_atomnames = [atom.name for atom in res.atoms]
            assert len(set(res_atomnames)) != len(res_atomnames), (
                f"Test assumes atom names are not unique per-residue in {res}"
            )
        assert off_topology.n_atoms == 32, "Test assumes topology has 32 atoms"

        # Perform the test
        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=ensure_unique_atom_names)

        # Check that the atom names are now unique across the topology (of 1 molecule)
        atom_names = set()
        for atom in omm_topology.atoms():
            atom_names.add(atom.name)
        assert len(atom_names) == 32, "There should not be duplicate atom names in this output topology"

    @pytest.mark.parametrize("ensure_unique_atom_names", [True, "residues", "chains", False])
    def test_to_openmm_copies_molecules(self, ensure_unique_atom_names):
        """
        Check that generating new atom names doesn't affect the input topology
        """
        # Create OpenFF topology with 1 ethanol and 2 benzenes.
        ethanol = Molecule.from_smiles("CCO")
        for atom in ethanol.atoms:
            atom.name = f"AT{atom.molecule_atom_index}"
        benzene = Molecule.from_smiles("c1ccccc1")
        off_topology = Topology.from_molecules(molecules=[ethanol, benzene, benzene])
        # Record the initial atom names to compare to later
        init_atomnames = [str(atom.name) for atom in off_topology.atoms]

        # This test uses molecules with no hierarchy schemes, so the parametrized
        # ensure_unique_atom_names values should behave identically (except False).
        assert not any([mol._hierarchy_schemes for mol in off_topology.molecules]), "Test assumes no hierarchy schemes"

        omm_topology = off_topology.to_openmm(ensure_unique_atom_names=ensure_unique_atom_names)

        # Get the atom names back from the initial molecules after calling to_openmm
        final_atomnames_mols = [atom.name for atom in [*ethanol.atoms, *benzene.atoms, *benzene.atoms]]
        # Get the atom names back from the initial topology after calling to_openmm
        final_atomnames_offtop = [atom.name for atom in off_topology.atoms]
        # Get the atom names back from the new OpenMM topology
        final_atomnames_ommtop = [atom.name for atom in omm_topology.atoms()]

        # Check the appropriate properties!
        assert init_atomnames == final_atomnames_mols, "Molecules' atom names were changed"
        assert init_atomnames == final_atomnames_offtop, "Topology's atom names were changed"
        if ensure_unique_atom_names:
            assert init_atomnames != final_atomnames_ommtop, "New atom names should've been generated but weren't"

    def test_group_chemically_identical_molecules(self):
        """Test behavior and caching of Topology.group_chemically_identical_molecules"""
        top = Topology()

        # Test for correct behavior with empty topology
        assert top._identify_chemically_identical_molecules() == {}

        # Test for correct behavior with topology of one ethanol
        top.add_molecule(create_ethanol())
        groupings = top.identical_molecule_groups

        def assert_first_ethanol_is_grouped_correctly(groupings):
            assert groupings[0][0] == (0, {i: i for i in range(9)})

        assert_first_ethanol_is_grouped_correctly(groupings)

        # Add an ethanol in reversed order
        top.add_molecule(create_reversed_ethanol())
        groupings = top.identical_molecule_groups

        def assert_reversed_ethanol_is_grouped_correctly(groupings):
            # Ensure that the second ethanol knows it's the same chemical species as the first ethanol
            assert groupings[0][1][0] == 1
            # Ensure that the second ethanol has the heavy atoms reversed
            assert groupings[0][1][1][0] == 8  # C
            assert groupings[0][1][1][1] == 7  # C
            assert groupings[0][1][1][2] == 6  # O
            # (we only check the hydroxyl H, since the other Hs have multiple valid matches)
            assert groupings[0][1][1][8] == 0  # HO

        assert_first_ethanol_is_grouped_correctly(groupings)
        assert_reversed_ethanol_is_grouped_correctly(groupings)

        # Add a cyclohexane, which should be unique from all the other molecules
        top.add_molecule(create_cyclohexane())

        def assert_cyclohexane_is_grouped_correctly(groupings):
            assert len(groupings[2]) == 1
            assert groupings[2][0] == (2, {i: i for i in range(18)})

        groupings = top.identical_molecule_groups
        assert_first_ethanol_is_grouped_correctly(groupings)
        assert_reversed_ethanol_is_grouped_correctly(groupings)
        assert_cyclohexane_is_grouped_correctly(groupings)

        # Add a third ethanol, in the same order as the first
        top.add_molecule(create_ethanol())

        def assert_last_ethanol_is_grouped_correctly(groupings):
            # Ensure that the last ethanol knows it's the same chemical species as the first ethanol
            assert groupings[0][2][0] == 3
            # Ensure that the second ethanol has the heavy atoms matched correctly
            assert groupings[0][2][1][0] == 0
            assert groupings[0][2][1][1] == 1
            assert groupings[0][2][1][2] == 2
            # Ensure that the second ethanol has the hydroxyl hydrogen matched correctly
            assert groupings[0][2][1][8] == 8

        groupings = top.identical_molecule_groups
        assert_first_ethanol_is_grouped_correctly(groupings)
        assert_reversed_ethanol_is_grouped_correctly(groupings)
        assert_cyclohexane_is_grouped_correctly(groupings)
        assert_last_ethanol_is_grouped_correctly(groupings)

    def test_identical_molecule_groups_mixed_topology(self, mixed_topology):
        assert len(mixed_topology.identical_molecule_groups) == 2

    @requires_openeye
    def test_chemical_environments_matches_OE(self):
        """Test Topology.chemical_environment_matches"""
        toolkit_wrapper = OpenEyeToolkitWrapper()
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/packmol_boxes/cyclohexane_ethanol_0.4_0.6.pdb"))
        # toolkit_wrapper = RDKitToolkitWrapper()
        molecules = [
            Molecule.from_file(get_data_file_path(name))
            for name in ("molecules/ethanol.mol2", "molecules/cyclohexane.mol2")
        ]
        topology = Topology.from_openmm(pdbfile.topology, unique_molecules=molecules)
        # Test for substructure match
        matches = topology.chemical_environment_matches("[C:1]-[C:2]-[O:3]", toolkit_registry=toolkit_wrapper)
        assert len(matches) == 143
        assert matches[0].topology_atom_indices == (1728, 1729, 1730)
        # Test for whole-molecule match
        matches = topology.chemical_environment_matches(
            "[H][C:1]([H])([H])-[C:2]([H])([H])-[O:3][H]",
            toolkit_registry=toolkit_wrapper,
        )
        assert len(matches) == 1716  # 143 * 12 (there are 12 possible hydrogen mappings)
        assert matches[0].topology_atom_indices == (1728, 1729, 1730)
        # Search for a substructure that isn't there
        matches = topology.chemical_environment_matches("[C][C:1]-[C:2]-[O:3]", toolkit_registry=toolkit_wrapper)
        assert len(matches) == 0

    @requires_rdkit
    def test_chemical_environments_matches_RDK(self):
        """Test Topology.chemical_environment_matches"""
        toolkit_wrapper = RDKitToolkitWrapper()
        pdbfile = openmm.app.PDBFile(get_data_file_path("systems/packmol_boxes/cyclohexane_ethanol_0.4_0.6.pdb"))
        # toolkit_wrapper = RDKitToolkitWrapper()
        # molecules = [Molecule.from_file(get_data_file_path(name)) for name in ('molecules/ethanol.mol2',
        #                                                                      'molecules/cyclohexane.mol2')]
        molecules = []
        molecules.append(Molecule.from_smiles("CCO"))
        molecules.append(Molecule.from_smiles("C1CCCCC1"))
        topology = Topology.from_openmm(pdbfile.topology, unique_molecules=molecules)
        # Count CCO matches
        matches = topology.chemical_environment_matches("[C:1]-[C:2]-[O:3]", toolkit_registry=toolkit_wrapper)
        assert len(matches) == 143
        assert matches[0].topology_atom_indices == (1728, 1729, 1730)
        matches = topology.chemical_environment_matches(
            "[H][C:1]([H])([H])-[C:2]([H])([H])-[O:3][H]",
            toolkit_registry=toolkit_wrapper,
        )
        assert len(matches) == 1716  # 143 * 12 (there are 12 possible hydrogen mappings)
        assert matches[0].topology_atom_indices == (1728, 1729, 1730)
        # Search for a substructure that isn't there
        matches = topology.chemical_environment_matches("[C][C:1]-[C:2]-[O:3]", toolkit_registry=toolkit_wrapper)
        assert len(matches) == 0

    def test_topology_hierarchy_iterators(
        self,
    ):
        top = Topology()
        # Ensure that an empty topology has no residues defined
        residues = list(top.hierarchy_iterator("residues"))
        assert residues == []
        # Ensure that a topology with no metadata has no residues defined
        top.add_molecule(dipeptide())
        residues = list(top.hierarchy_iterator("residues"))
        assert residues == []
        # Ensure that a topology with residues perceived has residues but not chains
        top.add_molecule(dipeptide_residues_perceived())
        residues = list(top.hierarchy_iterator("residues"))
        chains = list(top.hierarchy_iterator("chains"))
        assert chains == []
        assert [res.identifier for res in residues] == [
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "ALA"),
        ]
        # Ensure that adding molecules WITH hierarchy perceived DOES give the
        # topology residues and chains to iterate over
        top.add_molecule(dipeptide_hierarchy_added())
        top.add_molecule(cyx_hierarchy_added())
        residues = list(top.hierarchy_iterator("residues"))
        chains = list(top.hierarchy_iterator("chains"))
        assert [res.identifier for res in residues] == [
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "ALA"),
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "ALA"),
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "CYS"),
            ("None", "3", " ", "NME"),
            ("None", "4", " ", "ACE"),
            ("None", "5", " ", "CYS"),
            ("None", "6", " ", "NME"),
        ]
        # First chain hierarchy element is from dipeptide_hierarchy_added,
        # second is from cyx_hierarchy_added. Both have the same uniqueness
        # identifier; unclear that this behaviour is desired --- Perhaps
        # Topology.hierarchy_iterator should consolidate hierarchy elements from
        # different molecules?
        assert len(chains) == 2
        # Haven't changed anything, so updating hierarchy schemes should give
        # same results
        top.molecule(3).update_hierarchy_schemes()
        residues = list(top.hierarchy_iterator("residues"))
        chains = list(top.hierarchy_iterator("chains"))
        assert [res.identifier for res in residues] == [
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "ALA"),
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "ALA"),
            ("None", "1", " ", "ACE"),
            ("None", "2", " ", "CYS"),
            ("None", "3", " ", "NME"),
            ("None", "4", " ", "ACE"),
            ("None", "5", " ", "CYS"),
            ("None", "6", " ", "NME"),
        ]
        assert len(chains) == 2


@skip_if_missing("nglview")
class TestTopologyVisaulization:
    @pytest.mark.slow
    @requires_rdkit
    def test_visualize_basic(self):
        import nglview

        topology = Topology.from_pdb(
            get_data_file_path(
                "systems/test_systems/T4_lysozyme_water_ions.pdb",
            )
        )

        assert isinstance(topology.visualize(), nglview.NGLWidget)

    @requires_rdkit
    @skip_if_missing("nglview")
    def test_missing_positions(self):
        import nglview

        water = create_water()
        ammonia = create_ammonia()

        with pytest.raises(MissingConformersError):
            water.to_topology().visualize()

        with pytest.raises(MissingConformersError):
            Topology.from_molecules([water, ammonia]).visualize()

        water.generate_conformers()

        with pytest.raises(MissingConformersError):
            Topology.from_molecules([water, ammonia]).visualize()

        ammonia.generate_conformers()

        assert isinstance(
            Topology.from_molecules([water, ammonia]).visualize(),
            nglview.NGLWidget,
        )


class TestAddTopology:
    def test_add_basic(self):
        topology1 = Molecule.from_smiles("O").to_topology()
        topology2 = Molecule.from_smiles("CO").to_topology()

        topology3 = topology1 + topology2

        assert topology3.n_atoms == 9
        assert topology3.n_bonds == 7
        assert topology3.n_molecules == 2

    def test_add_inplace(self):
        topology1 = Molecule.from_smiles("O").to_topology()
        topology2 = Molecule.from_smiles("CO").to_topology()

        topology3 = topology1 + topology2
        topology1 += topology2

        for attr in ["n_atoms", "n_bonds", "n_molecules"]:
            assert getattr(topology1, attr) == getattr(topology3, attr)

    def test_add_invalidate_cache(self):
        topology1 = Molecule.from_smiles("O").to_topology()
        topology2 = Molecule.from_smiles("CO").to_topology()

        topology1.add_constraint(0, 1, 1.01 * unit.angstrom)
        topology2.identical_molecule_groups

        assert topology1.constrained_atom_pairs[(0, 1)] == 1.01 * unit.angstrom
        assert len(topology2._cached_chemically_identical_molecules) == 1
        # Do a basic test of topology.atom_index which forces topology2
        # to build its atom index cache
        assert topology2.atom_index(topology2.atom(2)) == 2

        topology3 = topology1 + topology2

        assert topology3._cached_chemically_identical_molecules is None
        # Query the same atom as above, but in topology 3. If the cache isn't invalidated
        # then this will still have the old atom index (2), but if it's correctly
        # invalidated and rebuilt, it will have an index of 5.
        assert topology3.atom_index(topology3.atom(5)) == 5

        # Constrained atom pairs are intentionally not removed
        assert topology3.constrained_atom_pairs[(0, 1)] == 1.01 * unit.angstrom

    def test_add_with_constraints(self):
        # See https://github.com/openforcefield/openff-toolkit/pull/1194#discussion_r834768068
        methane = Molecule.from_mapped_smiles("[H:2][C:1]([H:3])([H:4])[H:5]").to_topology()
        water = Molecule.from_mapped_smiles("[H:2][O:1][H:3]").to_topology()

        # Constrain one C-H bond in methane and H-H in water (0-indexed)
        methane.add_constraint(0, 1)
        water.add_constraint(1, 2, unit.Quantity(1.234, unit.angstrom))

        combined_topology = methane + water

        # Constraints are tracked i-j and j-i, so this dict is length 4
        assert len(combined_topology.constrained_atom_pairs) == 4

        # Methane is the first molecule, so (0, 1) is conserved. The atoms in the constrained
        # pair in water are offset by the number of atoms in methane (5)
        assert ((0, 1)) in combined_topology.constrained_atom_pairs
        assert ((1, 0)) in combined_topology.constrained_atom_pairs
        assert ((6, 7)) in combined_topology.constrained_atom_pairs
        assert ((7, 6)) in combined_topology.constrained_atom_pairs

        assert combined_topology.constrained_atom_pairs[(0, 1)]
        assert combined_topology.constrained_atom_pairs[(1, 0)]
        assert combined_topology.constrained_atom_pairs[(6, 7)] == unit.Quantity(1.234, unit.angstrom)
        assert combined_topology.constrained_atom_pairs[(7, 6)] == unit.Quantity(1.234, unit.angstrom)


def residue_equality_check(residue1, residue2):
    """Hack to work around #1659."""
    assert residue1.n_atoms == residue2.n_atoms
    assert residue1.residue_number == residue2.residue_number
    assert residue1.residue_name == residue2.residue_name
    assert residue1.chain_id == residue2.chain_id
    assert residue1.insertion_code == residue2.insertion_code


class TestTopologyHierarchyIterators:
    @requires_rdkit
    def test_single_small_peptide(
        self,
    ):
        protein_path = get_data_file_path("proteins/ace-ala-nh2.pdb")

        topology = Topology.from_pdb(protein_path)
        molecule = Molecule.from_polymer_pdb(protein_path)

        assert hasattr(topology, "residues")

        assert len(topology.residues) == len(molecule.residues)

        for topology_residue, molecule_residue in zip(
            topology.residues,
            molecule.residues,
        ):
            residue_equality_check(
                topology_residue,
                molecule_residue,
            )

    def test_no_iterators(self):
        topology = Molecule.from_smiles("CCO").to_topology()

        with pytest.raises(
            AttributeError,
            match="'Topology' object has no attribute 'residues'",
        ):
            topology.residues

    @requires_rdkit
    def test_error_when_mixed_iterators(
        self,
    ):
        """Test that an error is raised when a topology has molecules with and without an iterator."""
        protein_path = get_data_file_path("proteins/ace-ala-nh2.pdb")

        topology = Topology.from_pdb(protein_path)
        topology.add_molecule(Molecule.from_smiles("CCO"))

        with pytest.raises(
            AttributeError,
            match="'Topology' object has no attribute 'residues'",
        ):
            topology.residues

    @requires_rdkit
    def test_molecule_order_wins_over_residue_order(
        self,
    ):
        """Test that no effort is made to sort residues by residue number across molecules."""
        protein_path = get_data_file_path("proteins/ace-ala-nh2.pdb")

        protein = Topology.from_pdb(protein_path).molecule(0)
        protein_copy = deepcopy(protein)

        topology = Topology.from_molecules([protein, protein_copy])

        assert topology.residues[0].residue_number == topology.residues[3].residue_number
        assert topology.residues[1].residue_number == topology.residues[4].residue_number
        assert topology.residues[2].residue_number == topology.residues[5].residue_number

        assert int(topology.residues[2].residue_number) > int(topology.residues[3].residue_number)

    @pytest.mark.skip(reason="Undefined behavior upstream, see #1660")
    def test_clashing_hierarchy_scheme_iterator_name(
        self,
    ):
        molecule = Molecule.from_smiles("CCO")
        molecule.add_hierarchy_scheme(
            uniqueness_criteria=("magic",),
            iterator_name="atoms",
        )

        topology = molecule.to_topology()

        with pytest.raises(HierarchyIteratorNameConflictError):
            topology.atoms


class TestTopologySerialization:
    @pytest.fixture
    def oleic_acid(self):
        """Simple floppy molecule that can be assured to have multiple conformers"""
        return Molecule.from_smiles(r"CCCCCCCC\C=C/CCCCCCCC(O)=O")

    @pytest.mark.parametrize(("with_conformers"), [True, False])
    @pytest.mark.parametrize(("n_molecules"), [1, 2])
    @pytest.mark.parametrize(("format"), ["dict", "json"])
    def test_roundtrip(self, oleic_acid, with_conformers, n_molecules, format):
        if with_conformers:
            n_conformers = 2
            oleic_acid.generate_conformers(n_conformers=n_conformers)
        else:
            n_conformers = 0

        if format == "dict":
            roundtrip = Topology.from_dict(Topology.from_molecules(n_molecules * [oleic_acid]).to_dict())
        elif format == "json":
            roundtrip = Topology.from_json(Topology.from_molecules(n_molecules * [oleic_acid]).to_json())

        assert roundtrip.n_molecules == n_molecules
        assert roundtrip.n_atoms == oleic_acid.n_atoms * n_molecules
        assert next(iter(roundtrip.molecules)).n_conformers == n_conformers

    @pytest.mark.parametrize("format", ["dict", "json"])
    def test_roundtrip_simple_molecules(self, mixed_topology, format):
        if format == "dict":
            roundtrip = Topology.from_dict(mixed_topology.to_dict())
        elif format == "json":
            roundtrip = Topology.from_json(mixed_topology.to_json())

        assert roundtrip.n_molecules == mixed_topology.n_molecules
        assert roundtrip.n_atoms == mixed_topology.n_atoms


@pytest.mark.parametrize(
    ("n_degrees", "num_pairs"),
    [
        (6, 0),
        (5, 3),
        (4, 14),
        (3, 28),
    ],
)
def test_nth_degree_neighbors(n_degrees, num_pairs):
    smiles = ["c1ccccc1", "N1ONON1"]
    topology = Topology.from_molecules([Molecule.from_smiles(smi) for smi in smiles])

    # See test_molecule.TestMolecule.test_nth_degree_neighbors_rings for values
    num_pairs_found = len([*topology.nth_degree_neighbors(n_degrees=n_degrees)])
    assert num_pairs_found == num_pairs


def _tagsorted_dict_init_ref_key(tsd):
    if tsd is None:
        tsd = TagSortedDict()

        ref_key = (0, 1, 2)
        tsd[ref_key] = 5
    else:
        ref_key = next(x for x in tsd)

    return tsd, ref_key


@pytest.mark.parametrize("tsd", [None, TagSortedDict({(0, 1, 2): 5})])
def test_tagsorted_dict_deduplication(tsd):
    """Test that all permutations of a key are present if one permutation is stored"""
    tsd, ref_key = _tagsorted_dict_init_ref_key(tsd)

    # only has one key, but all permutations match
    for key in itertools.permutations(ref_key):
        assert key in tsd

    assert len(tsd) == 1


@pytest.mark.parametrize("tsd", [None, TagSortedDict({(0, 1, 2): 5})])
def test_tagsorted_dict_permutation_equivalence(tsd):
    """Test that all permutations of a key would return the same result"""
    tsd, ref_key = _tagsorted_dict_init_ref_key(tsd)

    # lookups using any permutation will give the same return
    for key in itertools.permutations(ref_key):
        assert tsd[key] == 5

    assert len(tsd) == 1


@pytest.mark.parametrize("tsd", [None, TagSortedDict({(0, 1, 2): 5})])
def test_tagsorted_dict_key_transform(tsd):
    """Test that all key permutations transform to the same stored single key
    permutation"""
    tsd, ref_key = _tagsorted_dict_init_ref_key(tsd)

    # all permutations should resolve to ref_key
    for key in itertools.permutations(ref_key):
        tr_key = tsd.key_transform(key)
        assert tr_key == ref_key

    assert len(tsd) == 1


@pytest.mark.parametrize("tsd", [None, TagSortedDict({(0, 1, 2): 5})])
def test_tagsorted_dict_modify(tsd):
    """Test that modifying a key with another permutation replaces the original key"""
    tsd, ref_key = _tagsorted_dict_init_ref_key(tsd)

    # replace the ref_key since this is a permutation of it
    mod_key = (1, 0, 2)
    tsd[mod_key] = 6

    keys = list(tsd)
    assert ref_key not in keys

    for key in itertools.permutations(ref_key):
        assert key in tsd

    assert len(tsd) == 1  # should not be 2


@pytest.mark.parametrize("tsd", [TagSortedDict({(0, 1, 2): 5, (1, 2): 4})])
def test_tagsorted_dict_multiple_keys(tsd):
    """Test the use of multiple keys with similar values but different length"""
    tsd, ref_key = _tagsorted_dict_init_ref_key(tsd)

    # replace the ref_key since this is a permutation of it
    mod_key = (1, 0, 2)
    tsd[mod_key] = 6

    keys = list(tsd)
    assert ref_key not in keys  # ensure original key is gone

    for key in itertools.permutations(ref_key):
        assert key in tsd

    assert tsd[(2, 1)] == 4  # should be unchanged
    assert len(tsd) == 2  # should not be 3


@pytest.mark.parametrize("tsd", [TagSortedDict({(0, 1, 2): 5, (1, 2): 4})])
def test_tagsorted_dict_clear(tsd):
    """Test the clear method"""
    tsd, _ = _tagsorted_dict_init_ref_key(tsd)

    tsd.clear()

    assert len(tsd) == 0


class TestValenceDictKeyIndex:
    @pytest.mark.parametrize(
        "inkey, outkey",
        [
            [[0, 1], (0, 1)],
            [[1, 0], (0, 1)],
            [(1, 3, 2, 4), (1, 3, 2, 4)],
            [(4, 2, 3, 1), (1, 3, 2, 4)],
            [(1, 8, 3, 4, 2, 5), (1, 8, 3, 4, 2, 5)],
            [(5, 2, 4, 3, 8, 1), (1, 8, 3, 4, 2, 5)],
        ],
    )
    def test_key_transform(self, inkey, outkey):
        assert ValenceDict.key_transform(inkey) == outkey

    @pytest.mark.parametrize(
        "key, possible, index",
        [
            [[0, 1], None, 0],
            [[1, 0], None, 1],
            [(1, 3, 2, 4), None, 0],
            [(4, 2, 3, 1), None, 1],
            [(4, 2, 3, 1), [(4, 2, 3, 1)], 0],
            [(1, 8, 3, 4, 2, 5), None, 0],
            [(5, 2, 4, 3, 8, 1), None, 1],
            [(5, 2, 4, 3, 8, 1), [(5, 2, 4, 3, 8, 1)], 0],
        ],
    )
    def test_index_of(self, key, possible, index):
        assert ValenceDict.index_of(key, possible) == index

    def test_impossible_error(self):
        with pytest.raises(ValueError, match="Impossible permutations"):
            ValenceDict.index_of([0, 1, 2, 4], possible=[(1, 2, 3, 4)])

    def test_no_key(self):
        with pytest.raises(ValueError, match="not in possible"):
            ValenceDict.index_of([0, 1, 2, 4], possible=[(4, 2, 1, 0)])

    def test_construct(self):
        v = ValenceDict()
        v[(4, 2, 3, 1)] = 0
        assert (1, 3, 2, 4) in v
        assert (4, 2, 3, 1) in v
        assert v[(1, 3, 2, 4)] == 0


class TestImproperDictKeyIndex:
    @pytest.mark.parametrize(
        "inkey, outkey",
        [
            [(0, 1, 2, 3), (0, 1, 2, 3)],
            [(0, 1, 3, 2), (0, 1, 2, 3)],
            [(2, 1, 0, 3), (0, 1, 2, 3)],
            [(2, 1, 3, 0), (0, 1, 2, 3)],
            [(3, 1, 2, 0), (0, 1, 2, 3)],
            [(3, 1, 0, 2), (0, 1, 2, 3)],
        ],
    )
    def test_key_transform(self, inkey, outkey):
        assert ImproperDict.key_transform(inkey) == outkey

    @pytest.mark.parametrize(
        "key, index",
        [
            [(0, 1, 2, 3), 0],
            [(0, 1, 3, 2), 1],
            [(2, 1, 0, 3), 2],
            [(2, 1, 3, 0), 3],
            [(3, 1, 0, 2), 4],
            [(3, 1, 2, 0), 5],
        ],
    )
    def test_index_of_no_possible(self, key, index):
        assert ImproperDict.index_of(key) == index

    @pytest.mark.parametrize(
        "possible, index",
        [
            [[(3, 1, 0, 2)], 0],
            [[(3, 1, 0, 2), (3, 1, 0, 2)], 0],
            [[(0, 1, 2, 3), (3, 1, 0, 2)], 1],
            [[(2, 1, 3, 0), (3, 1, 0, 2)], 1],
            [[(0, 1, 3, 2), (3, 1, 0, 2), (3, 1, 2, 0)], 1],
            [[(0, 1, 3, 2), (0, 1, 2, 3), (3, 1, 0, 2)], 2],
        ],
    )
    def test_index_of_possible(self, possible, index):
        assert ImproperDict.index_of((3, 1, 0, 2), possible) == index

    def test_impossible_error(self):
        with pytest.raises(ValueError, match="Impossible permutations"):
            ImproperDict.index_of([0, 1, 2, 4], possible=[(1, 2, 3, 4)])

    def test_no_key(self):
        with pytest.raises(ValueError, match="not in possible"):
            ImproperDict.index_of([0, 1, 2, 4], possible=[(4, 1, 2, 0)])


class TestTopologyPositions:
    @pytest.mark.parametrize(
        "generate_positions",
        [
            # Test an array
            lambda n: np.arange(n * 3).reshape(n, 3),
            # Test a list of lists
            lambda n: [[i * 3, i * 3 + 1, i * 3 + 2] for i in range(n)],
            # Test a list of tuples
            lambda n: [(i * 3, i * 3 + 1, i * 3 + 2) for i in range(n)],
        ],
    )
    def test_set_positions(self, generate_positions):
        # Methane molecule with initial conformers
        methane = Molecule.from_mapped_smiles("[H:2][C:1]([H:3])([H:4])[H:5]")
        methane.generate_conformers()
        init_conformers = deepcopy(methane.conformers)

        # Water molecules without initial conformers
        water = Molecule.from_mapped_smiles("[H:2][O:1][H:3]")
        assert water._conformers is None

        # Water molecules with empty list of conformers
        water_emptyconfs = Molecule.from_mapped_smiles("[H:2][O:1][H:3]")
        water_emptyconfs._conformers = []

        # Compile topology
        topology = Topology.from_molecules(
            [
                methane,
                *[water] * 2,
                *[water_emptyconfs] * 2,
            ]
        )

        # Generate positions deterministically
        positions = Quantity(generate_positions(topology.n_atoms), unit.nanometer)

        # Run the method under test
        topology.set_positions(positions)

        # Make sure the input molecules haven't changed
        # (because adding them to the topology copies them)
        assert all(np.all(a == b) for a, b in zip(methane.conformers, init_conformers))
        assert not water.conformers

        # Now we're going to check all the molecules
        mol_iter = topology.molecules

        # Make sure the methane's first conformation is changed, but the others are left
        first_mol = next(mol_iter)
        assert np.all(first_mol.conformers[0] == positions[0:5, :])
        assert np.all(first_mol.conformers[1:] == init_conformers[1:])

        # Check the other molecules in the topology.
        # Reusing the iterator to skip the methane
        for i, mol in enumerate(mol_iter):
            # Methane is indices 0-4, so the first water we want to iterate
            # over (i==0) is indices 5, 6, 7, ie slice [5:8].
            start = i * 3 + 5
            stop = i * 3 + 8
            assert np.all(mol.conformers[0] == positions[start:stop, :])

    def test_set_positions_simple_molecule(self):
        """Reproduce issue #1867"""
        simple = _SimpleMolecule.from_molecule(Molecule.from_smiles("C=O"))

        topology = Topology.from_molecules([simple, simple])

        topology.set_positions(Quantity(np.zeros((topology.n_atoms, 3)), "nanometer"))

        positions = topology.get_positions()

        assert positions.shape == (topology.n_atoms, 3)
        assert positions.units == "nanometer"

    def test_set_positions_mixed_topology(self):
        """Reproduce issue #1867"""
        molecule = Molecule.from_smiles("C=O")
        simple = _SimpleMolecule.from_molecule(molecule)

        topology = Topology.from_molecules([molecule, simple])

        topology.set_positions(Quantity(np.zeros((topology.n_atoms, 3)), "nanometer"))

        positions = topology.get_positions()

        assert positions.shape == (topology.n_atoms, 3)
        assert positions.units == "nanometer"

    @pytest.fixture()
    def topology(self) -> Topology:
        methane = Molecule.from_mapped_smiles("[H:2][C:1]([H:3])([H:4])[H:5]")
        water = Molecule.from_mapped_smiles("[H:2][O:1][H:3]")
        topology = Topology.from_molecules([methane] + [water] * 4)

        return topology

    @pytest.fixture()
    def topology_with_positions(self, topology) -> Topology:
        # These conformers will obviously overlap, but they'll be the right data type
        for molecule in topology.molecules:
            molecule.generate_conformers(n_conformers=1)

        return topology

    def test_set_positions_fails_without_units(self, topology):
        # Generate positions without units deterministically
        positions_no_units = np.arange(topology.n_atoms * 3).reshape(-1, 3)

        with pytest.raises(
            IncompatibleUnitError,
            match=re.escape("array should be an OpenFF Quantity with dimensions of length"),
        ):
            topology.set_positions(positions_no_units)

    @pytest.mark.parametrize(
        "generate_shape",
        [
            lambda n: (3, n),  # right size, backwards
            lambda n: (n, 1, 3),  # right size, one extra dimension
            lambda n: (n * 3,),  # right size, 1D array
            lambda _: (0,),  # No positions
            lambda n: (n + 1, 3),  # Right shape, one too many atoms
            lambda n: (n - 1, 3),  # Right shape, one too few atoms
            lambda n: (n * 3, 3),  # Right shape, 3 times too many atoms
            lambda n: (n, 1),  # 1D chemistry is not real
        ],
    )
    def test_set_positions_fails_with_wrong_shape(
        self,
        topology,
        generate_shape,
    ):
        # Generate positions without units deterministically
        n_atoms = topology.n_atoms
        shape = generate_shape(n_atoms)
        size = np.prod(shape)
        positions_wrong_shape = Quantity(
            np.arange(size).reshape(*shape),
            unit.nanometer,
        )

        with pytest.raises(
            WrongShapeError,
            match=re.escape(f"Array has shape {shape} but should have shape {(n_atoms, 3)}"),
        ):
            topology.set_positions(positions_wrong_shape)

    def test_get_positions(self, topology):
        # Generate positions deterministically
        positions = Quantity(np.arange(topology.n_atoms * 3).reshape(-1, 3), unit.nanometer)
        topology.set_positions(positions)

        # Check that the positions match
        positions_out = topology.get_positions()
        assert np.all(positions_out == positions)
        assert positions_out is not positions

        # Set a position in positions_out and check that it does not alter the
        # underlying conformer
        positions_out[0, 0] = -1.0 * unit.nanometer  # Negative positions cannot be generated
        assert np.all(next(topology.molecules).conformers[0] != -1.0 * unit.nanometer)

    def test_get_positions_none(self, topology):
        # No positions when conformers are None
        assert topology.get_positions() is None

        # No positions when conformer is empty
        topology._molecules[0]._conformers = []
        assert topology.get_positions() is None

        # Positions for everything but first molecule
        positions = Quantity(
            np.arange(topology.n_atoms * 3).reshape(-1, 3),
            unit.nanometer,
        )
        topology.set_positions(positions)
        topology._molecules[0]._conformers = None
        assert topology.get_positions() is None

    def test_clear_and_re_set_positions(self, topology_with_positions):
        initial_positions = topology_with_positions.get_positions()
        assert initial_positions is not None
        assert initial_positions.shape == (topology_with_positions.n_atoms, 3)

        with pytest.raises(
            ValueError,
            match=r"cannot be None.*use clear_positions",
        ):
            topology_with_positions.set_positions(None)

        topology_with_positions.clear_positions()

        assert topology_with_positions.get_positions() is None

        for molecule in topology_with_positions.molecules:
            assert molecule.conformers is None

        # re-set positions back to their original values
        topology_with_positions.set_positions(initial_positions)

        assert initial_positions is not None
        assert initial_positions.shape == (topology_with_positions.n_atoms, 3)


@requires_rdkit
class TestTopologyFromPdbCustomSubstructures:
    def test_atomic_num_spec(self):
        with pytest.raises(SubstructureAtomSmartsInvalid):
            PE_substructs = {
                "PE": ["[CD4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]"]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_monomer_connectivity(self):
        with pytest.raises(SubstructureAtomSmartsInvalid):
            PE_substructs = {
                "PE": [
                    "[#6D3+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]"
                ]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_formal_charge_spec(self):
        with pytest.raises(SubstructureAtomSmartsInvalid):
            PE_substructs = {
                "PE": ["[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]"]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_bond_type_spec(self):
        with pytest.raises(SubstructureBondSmartsInvalid):
            PE_substructs = {
                "PE": [
                    "[#6D4+0:9](~[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]"
                ]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_duplicate_monomers(self):
        with pytest.raises(NonUniqueSubstructureName):
            PE_substructs = {
                "LEU": [
                    "[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]"
                ]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_ambiguous_bond_info_check(self):
        with pytest.raises(AmbiguousBondChemicalAssignment):
            PE_substructs = {
                "PE": [
                    "[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]",
                    "[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(=[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]",
                ]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_ambiguous_formal_charge_check(self):
        with pytest.raises(AmbiguousAtomChemicalAssignment):
            PE_substructs = {
                "PE": [
                    "[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+0:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]",
                    "[#6D4+0:9](-[#1D1+0:10])(-[#1D1+0:11])(-[#6D4+1:12](-[#1D1+0:13])(-[#1D1+0:14])-[*:15])-[*:16]",
                ]
            }
            Topology.from_pdb(
                get_data_file_path("systems/test_systems/PE.pdb"),
                _custom_substructures=PE_substructs,
            )

    def test_successful_PE_loading(self):
        PE_substructs = {
            "PE": [
                "[#6D4+0:2](-[#1D1+0:3])(-[#1D1+0:4])(-[#6D4+0:5](-[#1D1+0:6])(-[#1D1+0:7])-[*:8])-[*:1]",
                "[#6D4+0:2](-[#1D1+0:3])(-[#1D1+0:4])(-[#6D4+0:5](-[#1D1+0:6])(-[#1D1+0:7])-[#1D1+0:8])-[*:1]",
                "[#6D4+0:2](-[#1D1+0:3])(-[#1D1+0:4])(-[#6D4+0:5](-[#1D1+0:6])(-[#1D1+0:7])-[*:8])-[#1D1+0:1]",
            ]
        }
        Topology.from_pdb(
            get_data_file_path("systems/test_systems/PE.pdb"),
            _custom_substructures=PE_substructs,
        )

    def test_symmetrical_group_COO(self):
        from rdkit import Chem

        substructure_smarts = (
            "[#7D4+:1](-[#6D4+0:2](-[#6D3+0:3](=[#8D1+0:4])-[#8D1-:6])(-[#6D4+0:5](-[#1D1+0:8])(-"
            "[#1D1+0:9])-[#1D1+0:10])-[#1D1+0:7])(-[#1D1+0:11])(-[#1D1+0:12])-[#1D1+0:13]"
        )
        ref = Chem.MolFromSmarts(substructure_smarts)
        rdkit_wrapper = RDKitToolkitWrapper()
        fuzzy, _ = rdkit_wrapper._fuzzy_query(ref)
        sym_atoms, sym_bonds = rdkit_wrapper._get_symmetrical_groups(fuzzy, ref)

        assert sorted(sym_atoms) == [3, 4]
        assert sorted(sym_bonds) == [(2, 3), (2, 4)]

    def test_symmetrical_group_ARG(self):
        from rdkit import Chem

        substructure_smarts = (
            "[#7D4+:1](-[#6D4+0:2](-[#6D3+0:3](=[#8D1+0:4])-[#8D1-:12])(-[#6D4+0:5](-[#6D4+0:6](-"
            "[#6D4+0:7](-[#7D3+0:8](-[#6D3+0:9](-[#7D3+0:10](-[#1D1+0:21])-[#1D1+0:22])=[#7D3+:11"
            "](-[#1D1+0:23])-[#1D1+0:24])-[#1D1+0:20])(-[#1D1+0:18])-[#1D1+0:19])(-[#1D1+0:16])-["
            "#1D1+0:17])(-[#1D1+0:14])-[#1D1+0:15])-[#1D1+0:13])(-[#1D1+0:25])(-[#1D1+0:26])-[#1D"
            "1+0:27]"
        )
        ref = Chem.MolFromSmarts(substructure_smarts)
        rdkit_wrapper = RDKitToolkitWrapper()
        fuzzy, _ = rdkit_wrapper._fuzzy_query(ref)
        sym_atoms, sym_bonds = rdkit_wrapper._get_symmetrical_groups(fuzzy, ref)

        assert sorted(sym_atoms) == [3, 4, 10, 13]
        assert sorted(sym_bonds) == [(2, 3), (2, 4), (9, 10), (9, 13)]


class TestBoundingSphere:
    def _topology_with_positions(self, positions_nm: np.ndarray) -> Topology:
        argon = Molecule.from_smiles("[Ar]")
        top = Topology.from_molecules([argon] * len(positions_nm))
        top.set_positions(Quantity(positions_nm, unit.nanometer))
        return top

    def test_no_positions_raises(self):
        top = Topology.from_molecules([Molecule.from_smiles("[Ar]")])
        with pytest.raises(MissingConformersError):
            top.bounding_sphere_diameter()

    def test_single_atom(self):
        top = self._topology_with_positions(np.array([[0.0, 0.0, 0.0]]))
        assert top.bounding_sphere_diameter().m_as(unit.nanometer) == pytest.approx(0.0, abs=1e-10)

    def test_two_atoms(self):
        # 3-4-5 triangle, diameter should be exactly 5 nm
        positions = np.array([[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]])
        top = self._topology_with_positions(positions)
        assert top.bounding_sphere_diameter().m_as(unit.nanometer) == pytest.approx(5.0)

    def test_equilateral_triangle(self):
        # Min sphere is the circumsphere — all 3 vertices on the boundary
        # Side 2 nm, circumdiameter = 4/sqrt(3) nm
        positions = np.array(
            [
                [1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, np.sqrt(3.0), 0.0],
            ]
        )
        top = self._topology_with_positions(positions)
        expected = 4.0 / np.sqrt(3.0)
        assert top.bounding_sphere_diameter().m_as(unit.nanometer) == pytest.approx(expected, rel=1e-6)

    def test_regular_tetrahedron(self):
        # All 4 vertices on the min sphere
        # Edge length = 2*sqrt(2) nm, circumdiameter = 2*sqrt(3) nm
        positions = np.array(
            [
                [1.0, 1.0, 1.0],
                [1.0, -1.0, -1.0],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0],
            ]
        )
        top = self._topology_with_positions(positions)
        expected = 2.0 * np.sqrt(3.0)
        assert top.bounding_sphere_diameter().m_as(unit.nanometer) == pytest.approx(expected, rel=1e-6)

    def test_sphere_surface(self):
        # Points on a sphere — min sphere diameter equals 2 * radius exactly
        rng = np.random.default_rng(2024)
        n, radius = 500, 4.0
        phi = np.arccos(rng.uniform(-1.0, 1.0, n))
        theta = rng.uniform(0.0, 2 * np.pi, n)
        positions = radius * np.column_stack(
            [
                np.sin(phi) * np.cos(theta),
                np.sin(phi) * np.sin(theta),
                np.cos(phi),
            ]
        )
        top = self._topology_with_positions(positions)
        assert top.bounding_sphere_diameter().m_as(unit.nanometer) == pytest.approx(2 * radius, rel=1e-4)

    @pytest.mark.slow
    @pytest.mark.timeout(10)
    def test_50k_atoms_all_on_convex_hull(self):
        """50k atoms on a sphere surface — worst case: ConvexHull gives no reduction."""
        import time

        rng = np.random.default_rng(2024)
        n, radius = 50_000, 5.0
        phi = np.arccos(rng.uniform(-1.0, 1.0, n))
        theta = rng.uniform(0.0, 2 * np.pi, n)
        positions = radius * np.column_stack(
            [
                np.sin(phi) * np.cos(theta),
                np.sin(phi) * np.sin(theta),
                np.cos(phi),
            ]
        )
        top = self._topology_with_positions(positions)

        t0 = time.perf_counter()
        diameter = top.bounding_sphere_diameter()
        elapsed = time.perf_counter() - t0

        assert elapsed < 10.0, f"took {elapsed:.2f}s for {n} hull atoms"
        assert diameter.m_as(unit.nanometer) == pytest.approx(2 * radius, rel=1e-3)


class TestMixedTopology:
    def test_reinitialized_mixed_topology(self, mixed_topology):
        copied = Topology(mixed_topology)

        assert copied.n_atoms == mixed_topology.n_atoms
        assert copied.n_bonds == mixed_topology.n_bonds
        assert copied.n_molecules == mixed_topology.n_molecules

        assert (
            copied.atom(int(copied.n_atoms / 2)).atomic_number
            == mixed_topology.atom(int(mixed_topology.n_atoms / 2)).atomic_number
        )
