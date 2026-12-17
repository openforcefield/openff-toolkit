from io import StringIO

import pytest

from openff.toolkit import Topology
from openff.toolkit.topology.pdb.ccd._ccdcache import CcdCache
from openff.toolkit.topology.pdb.exceptions import PdbResidueMatchError
from openff.toolkit.topology.pdb.residue import ResidueDefinition

from ..utils import cysteine_pair_pdblines, pdb_atom_line


def test_load_file_object(cys_pdblines: list[str], tmp_ccd_cache: CcdCache):
    with StringIO(initial_value="\n".join(cys_pdblines)) as f:
        top = Topology.from_pdb(f, residue_library=tmp_ccd_cache)
    assert top.n_atoms == 14


def test_conect_to_vsite():
    atom_records = [
        "ATOM      1  H   HPS     1      -0.664  -1.578  -0.633  1.00  0.00           H1+",
        "ATOM      2  EP  HPS     1      -0.105  -0.229  -0.633  1.00  0.00              ",
    ]
    conect_record = "CONECT    1    2"

    resdb = {
        "HPS": [
            ResidueDefinition.from_smiles(
                "[H+:1]",
                atom_names={1: "H"},
                virtual_sites=["EP"],
                residue_name="HPS",
            ),
        ],
    }

    with StringIO("\n".join(atom_records)) as f:
        Topology.from_pdb(f, residue_library=resdb)

        f.write(f"\n{conect_record}\n")
        f.seek(0)
        with pytest.raises(
            ValueError,
            match="|".join(
                [
                    r"\[H\+:1\] ··· didn't match: found CONECT record that could not be matched with a bond",
                    r"CONECT records without chemical information not supported",
                ],
            ),
        ):
            Topology.from_pdb(f, residue_library=resdb)


def _n_disulfides(topology: Topology) -> int:
    return sum(1 for bond in topology.bonds if bond.atom1.symbol == bond.atom2.symbol == "S")


def _net_charge(topology: Topology) -> int:
    return round(sum(molecule.total_charge.m for molecule in topology.molecules))


class TestGuessCrosslinksFromCoordinates:
    def test_cyx_requires_guessing_without_conect_records(self, tmp_ccd_cache: CcdCache):
        lines = "\n".join(cysteine_pair_pdblines("CYX", sulfur_distance=2.05))

        with pytest.raises(PdbResidueMatchError):
            Topology.from_pdb(StringIO(lines), residue_library=tmp_ccd_cache.with_amber_names())

    def test_cyx_disulfide_is_guessed(self, tmp_ccd_cache: CcdCache):
        lines = "\n".join(cysteine_pair_pdblines("CYX", sulfur_distance=2.05))

        topology = Topology.from_pdb(
            StringIO(lines),
            residue_library=tmp_ccd_cache.with_amber_names(),
            guess_crosslinks_from_coordinates=True,
        )

        assert topology.n_molecules == 1
        assert _n_disulfides(topology) == 1
        assert _net_charge(topology) == 0

    def test_cys_disulfide_is_guessed(self, tmp_ccd_cache: CcdCache):
        lines = "\n".join(cysteine_pair_pdblines("CYS", sulfur_distance=2.05))

        topology = Topology.from_pdb(
            StringIO(lines),
            residue_library=tmp_ccd_cache,
            guess_crosslinks_from_coordinates=True,
        )

        assert topology.n_molecules == 1
        assert _n_disulfides(topology) == 1
        assert _net_charge(topology) == 0

    def test_cys_without_hg_or_guessing_loads_as_thiolates(self, tmp_ccd_cache: CcdCache):
        """Without CONECT records or guessing, sulfurs missing HG are read as thiolates"""
        lines = "\n".join(cysteine_pair_pdblines("CYS", sulfur_distance=2.05))

        topology = Topology.from_pdb(StringIO(lines), residue_library=tmp_ccd_cache)

        assert topology.n_molecules == 2
        assert _n_disulfides(topology) == 0
        assert _net_charge(topology) == -2


class TestGuessElementsFromNames:
    ETHANOL_ATOMS = (
        ("C1", (0.000, 0.000, 0.000)),
        ("C2", (1.520, 0.000, 0.000)),
        ("O1", (2.000, 1.350, 0.000)),
        ("H1", (-0.360, -1.030, 0.000)),
        ("H2", (-0.360, 0.510, 0.890)),
        ("H3", (-0.360, 0.510, -0.890)),
        ("H4", (1.880, -0.510, 0.890)),
        ("H5", (1.880, -0.510, -0.890)),
        ("H6", (2.970, 1.350, 0.000)),
    )
    ETHANOL_CONECTS = (
        "CONECT    1    2    4    5    6",
        "CONECT    2    1    3    7    8",
        "CONECT    3    2    9",
        "CONECT    4    1",
        "CONECT    5    1",
        "CONECT    6    1",
        "CONECT    7    2",
        "CONECT    8    2",
        "CONECT    9    3",
    )

    @classmethod
    def ethanol_without_elements(cls) -> str:
        lines = [
            pdb_atom_line(serial, name, "UNL", 1, xyz, record="HETATM")
            for serial, (name, xyz) in enumerate(cls.ETHANOL_ATOMS, start=1)
        ]
        return "\n".join([*lines, *cls.ETHANOL_CONECTS, "END"])

    def test_additional_definitions_require_elements(self, tmp_ccd_cache: CcdCache):
        with pytest.raises(PdbResidueMatchError):
            Topology.from_pdb(
                StringIO(self.ethanol_without_elements()),
                residue_library=tmp_ccd_cache,
                additional_definitions=[ResidueDefinition.anon_from_smiles("CCO")],
            )

    def test_additional_definitions_match_guessed_elements(self, tmp_ccd_cache: CcdCache):
        topology = Topology.from_pdb(
            StringIO(self.ethanol_without_elements()),
            residue_library=tmp_ccd_cache,
            additional_definitions=[ResidueDefinition.anon_from_smiles("CCO")],
            guess_elements_from_names=True,
        )

        assert topology.n_molecules == 1
        assert [atom.symbol for atom in topology.atoms] == ["C", "C", "O", *["H"] * 6]
