import dataclasses
from pathlib import Path

import pytest

from openff.toolkit.topology.pdb import STD_CCD_CACHE
from openff.toolkit.topology.pdb._matching import (
    NoResidueDefinitions,
    ResidueMismatch,
    only_matched,
)
from openff.toolkit.topology.pdb._pdb_data import PdbData, ResidueMatch
from openff.toolkit.topology.pdb._utils import default_dict, unwrap
from openff.toolkit.topology.pdb.ccd._ccdcache import CcdCache
from openff.toolkit.topology.pdb.exceptions import PabloError, UnknownOrAmbiguousSerialInConectError
from openff.toolkit.topology.pdb.residue import AtomDefinition, BondDefinition, ResidueDefinition

from ..utils import cysteine_pair_pdblines, only_match, pdb_atom_line


def test_can_load_pdb_file_from_file_name(pdbfn: Path):
    data = PdbData.from_file(pdbfn)
    n_atom_records = len(
        [line for line in pdbfn.read_text().splitlines() if line.startswith("ATOM  ") or line.startswith("HETATM")],
    )
    for field_name in [
        "name",
        "model",
        "serial",
        "alt_loc",
        "res_name",
        "chain_id",
        "res_seq",
        "i_code",
        "x",
        "y",
        "z",
        "occupancy",
        "temp_factor",
        "element",
        "charge",
        "terminated",
        "conects",
    ]:
        assert len(getattr(data, field_name)) == n_atom_records


def test_can_load_pdb_file_from_file_oobject(pdbfn: Path):
    with open(pdbfn) as f:
        data = PdbData.from_file_object(f)
    n_atom_records = len(
        [line for line in pdbfn.read_text().splitlines() if line.startswith("ATOM  ") or line.startswith("HETATM")],
    )
    for field_name in [
        "name",
        "model",
        "serial",
        "alt_loc",
        "res_name",
        "chain_id",
        "res_seq",
        "i_code",
        "x",
        "y",
        "z",
        "occupancy",
        "temp_factor",
        "element",
        "charge",
        "terminated",
        "conects",
    ]:
        assert len(getattr(data, field_name)) == n_atom_records


def test_append_coord_line():
    data = PdbData()
    data._append_coord_line(
        "ATOM     16  HD2 LYS A   1      -1.806   9.969   9.991  1.00  0.00           H",
    )

    assert data == PdbData(
        line_no=[data._cursor],
        model=[None],
        serial=["16"],
        name=["HD2"],
        alt_loc=[""],
        res_name=["LYS"],
        chain_id=["A"],
        res_seq=["1"],
        i_code=[" "],
        x=[-1.806],
        y=[9.969],
        z=[9.991],
        occupancy=[1.00],
        temp_factor=[0.00],
        element=["H"],
        charge=[None],
        terminated=[False],
        serial_to_index=default_dict(list, {"16": [0]}),
        conects=[set()],
        cryst1_a=None,
        cryst1_b=None,
        cryst1_c=None,
        cryst1_alpha=None,
        cryst1_beta=None,
        cryst1_gamma=None,
    )


def test_parse_waters_pdb():
    pdblines = [
        "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1 ",
        "MODEL        1",
        "ATOM      1  H1  HOH A   1      -1.806   8.969   4.991  1.00  0.00           H",
        "ATOM      2  H2  HOH A   1      -2.806   9.969   4.991  0.99  0.00           H",
        "ATOM      3  O   HOH A   1      -1.806   9.969   4.991  1.00  0.00           O",
        "HETATM    4  H1  HOH A   2      -1.806   8.969   9.991  1.00  0.00           H",
        "HETATM    5  H2  HOH A   2      -2.806   9.969   9.991  1.00  0.00           H",
        "HETATM    6  O   HOH A   2      -1.806   9.969   9.991  1.00  0.00           O",
        "TER       7      HOH A   2",
        "CONECT    1    3",
        "CONECT    2    3",
        "CONECT    3    1    2",
        "CONECT    4    6",
        "CONECT    5    6",
        "CONECT    6    4    5",
        "ENDMDL",
    ]
    data = PdbData.parse_pdb(pdblines)

    assert data == PdbData(
        line_no=[3, 4, 5, 6, 7, 8],
        model=[1, 1, 1, 1, 1, 1],
        serial=["1", "2", "3", "4", "5", "6"],
        name=["H1", "H2", "O", "H1", "H2", "O"],
        alt_loc=["", "", "", "", "", ""],
        res_name=["HOH", "HOH", "HOH", "HOH", "HOH", "HOH"],
        chain_id=["A", "A", "A", "A", "A", "A"],
        res_seq=["1", "1", "1", "2", "2", "2"],
        i_code=[" ", " ", " ", " ", " ", " "],
        x=[-1.806, -2.806, -1.806, -1.806, -2.806, -1.806],
        y=[8.969, 9.969, 9.969, 8.969, 9.969, 9.969],
        z=[4.991, 4.991, 4.991, 9.991, 9.991, 9.991],
        occupancy=[1.00, 0.99, 1.00, 1.00, 1.00, 1.00],
        temp_factor=[0.00, 0.00, 0.00, 0.00, 0.00, 0.00],
        element=["H", "H", "O", "H", "H", "O"],
        charge=[None, None, None, None, None, None],
        terminated=[False, False, False, False, False, True],
        serial_to_index=default_dict(
            list,
            {"1": [0], "2": [1], "3": [2], "4": [3], "5": [4], "6": [5]},
        ),
        conects=[{2}, {2}, {0, 1}, {5}, {5}, {3, 4}],
        cryst1_a=10.0,
        cryst1_b=10.0,
        cryst1_c=10.0,
        cryst1_alpha=90.0,
        cryst1_beta=90.0,
        cryst1_gamma=90.0,
    )


def test_process_conects_produces_indices():
    serial_to_index: dict[str, list[int]] = {"3": [0], "4": [1]}
    lines: list[str] = ["CONECT    3    4"]

    conects = PdbData._process_conects(
        lines,
        serial_to_index,
        conects=[set(), set()],
        model=[None, None],
    )

    assert conects == [{1}, {0}]


def test_process_conects_works_with_multiple_models():
    serial_to_index: dict[str, list[int]] = {"3": [0, 2], "4": [1, 3]}
    model = [1, 1, 2, 2]
    conects: list[set[int]] = [set(), set(), set(), set()]
    lines: list[str] = ["CONECT    3    4"]

    conects = PdbData._process_conects(
        lines,
        serial_to_index,
        conects=conects,
        model=model,
    )

    assert conects == [{1}, {0}, {3}, {2}]


def test_process_conects_raises_when_ambiguous():
    serial_to_index: dict[str, list[int]] = {"3": [0], "4": [1, 2]}
    lines: list[str] = ["CONECT    3    4"]

    with pytest.raises(UnknownOrAmbiguousSerialInConectError):
        PdbData._process_conects(
            lines,
            serial_to_index,
            conects=[set(), set(), set()],
            model=[None, None, None],
        )


def test_process_conects_raises_when_serial_missing():
    serial_to_index: dict[str, list[int]] = {"3": [0], "4": [1, 2]}
    lines: list[str] = ["CONECT    3    5"]

    with pytest.raises(UnknownOrAmbiguousSerialInConectError):
        PdbData._process_conects(
            lines,
            serial_to_index,
            conects=[set(), set(), set()],
            model=[None, None, None],
        )


def test_residue_indices():
    data = PdbData(
        name=list("ABCDEFGHIJKL"),
        element=[" "] * 12,
        charge=[None] * 12,
        res_name=["HOH"] * 2 + ["GLY"] * 10,
        chain_id=["A"] * 4 + ["B"] * 8,
        res_seq=["1"] * 6 + ["2"] * 6,
        i_code=[" "] * 8 + ["A"] * 4,
        model=[None] * 12,
        alt_loc=[""] * 12,
        terminated=[False] * 9 + [True] + [False] * 2,
    )

    assert list(data.residue_indices) == [
        (0, 1),
        (2, 3),
        (4, 5),
        (6, 7),
        (8, 9),
        (10, 11),
    ]


def test_residue_indices_multimodel():
    data = PdbData(
        name=list("ABCDEFGHIJKL"),
        element=[" "] * 12,
        charge=[None] * 12,
        res_name=["HOH"] * 2 + ["GLY"] * 10,
        chain_id=["A"] * 4 + ["B"] * 8,
        res_seq=["1"] * 6 + ["2"] * 6,
        i_code=[" "] * 8 + ["A"] * 4,
        model=[None] * 10 + [1] * 2,
        alt_loc=[""] * 12,
        terminated=[False] * 12,
    )

    with pytest.warns(match="Multi-model files not supported"):
        residues_indices = list(data.residue_indices)

    assert residues_indices == [
        (0, 1),
        (2, 3),
        (4, 5),
        (6, 7),
        (8, 9),
    ]


def test_subset_matches_residue_raises_on_empty(
    hewl_data: PdbData,
    cys_def: ResidueDefinition,
):
    with pytest.raises(ValueError):
        hewl_data.subset_matches_residue([], cys_def)


def test_subset_matches_residue_succeeds_when_all_atoms_present(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
):
    assert unwrap(
        only_matched(
            cys_data.subset_matches_residue(
                [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13],
                cys_def,
            ),
        ),
    )


def test_subset_matches_residue_fails_on_multiply_matched_atom():
    res_def = ResidueDefinition(
        linking_bond=None,
        atoms=(
            AtomDefinition.with_defaults(name="H1", symbol="H", synonyms=["H"]),
            AtomDefinition.with_defaults(name="O", symbol="O", charge=-1),
        ),
        bonds=(BondDefinition.with_defaults(atom1="H1", atom2="O"),),
        crosslink=None,
        description="",
        residue_name="UNK",
        virtual_sites=(),
    )
    charges: list[int | None] = [None, None]
    elements = ["", ""]
    assert not unwrap(
        PdbData(
            name=["H1", "H"],
            charge=charges,
            element=elements,
        ).subset_matches_residue([0, 1], res_def),
    )
    assert unwrap(
        only_matched(
            PdbData(
                name=["O", "H"],
                charge=charges,
                element=elements,
            ).subset_matches_residue([0, 1], res_def),
        ),
    )


def test_subset_matches_residue_succeeds_when_all_leaving_atoms_absent(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
):
    leaving_atoms = {atom.name for atom in cys_def.atoms if atom.leaving}
    assert unwrap(
        only_matched(
            cys_data.subset_matches_residue(
                [i for i, name in enumerate(cys_data.name) if name not in leaving_atoms],
                cys_def,
            ),
        ),
    )


def test_subset_matches_residue_fails_when_nonleaving_atom_missing(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
):
    # Missing atom 1 (CA), a non-leaving atom
    assert cys_data.name[1] == "CA"
    assert cys_def.name_to_atom["CA"].leaving is False
    assert not unwrap(
        cys_data.subset_matches_residue(
            [0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13],
            cys_def,
        ),
    )


def test_subset_matches_residue_fails_when_linkage_leaving_atoms_partially_missing(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
):
    # Missing atom 13 (HXT), one of two posterior bond leaving atoms
    assert cys_data.name[13] == "HXT"
    assert not unwrap(
        cys_data.subset_matches_residue(
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
            cys_def,
        ),
    )


@pytest.mark.parametrize("bond_name", ("prior_bond", "posterior_bond", "crosslink"))
def test_subset_matches_residue_succeeds_when_posterior_bond_leaving_atoms_missing(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
    bond_name: str,
):
    subset = [i for i, name in enumerate(cys_data.name) if name not in getattr(cys_def, f"_{bond_name}_leaving_atoms")]
    assert len(subset) in [12, 13]
    assert unwrap(only_matched(cys_data.subset_matches_residue(subset, cys_def)))


def test_subset_matches_residue_fails_on_element_mismatch(
    cys_def: ResidueDefinition,
    cys_data: PdbData,
):
    cys_data.element[5] = "Zr"
    assert not unwrap(
        cys_data.subset_matches_residue(range(len(cys_def.atoms)), cys_def),
    )


def test_subset_matches_residue_tolerates_none_charge_and_empty_element():
    resdef = ResidueDefinition(
        atoms=(AtomDefinition.with_defaults("H", "H", charge=1),),
        bonds=(),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HPL",
        virtual_sites=(),
    )
    data = PdbData(name=["H"], element=[""], charge=[None])
    assert unwrap(only_matched(data.subset_matches_residue([0], resdef)))


def test_subset_matches_residue_tolerates_wrong_case_element():
    resdef = ResidueDefinition(
        atoms=(AtomDefinition.with_defaults("H", "H", charge=1),),
        bonds=(),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HPL",
        virtual_sites=(),
    )
    data = PdbData(name=["H"], element=["h"], charge=[1])
    assert unwrap(only_matched(data.subset_matches_residue([0], resdef)))


def test_rescue_partial_matches_with_conect_records_tolerates_wrong_case_element():
    resdef = ResidueDefinition(
        atoms=(
            AtomDefinition.with_defaults("H1", "H"),
            AtomDefinition.with_defaults("CL1", "Cl"),
        ),
        bonds=(BondDefinition.with_defaults("H1", "CL1"),),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HCL",
        virtual_sites=(),
    )
    # Atom names don't match the definition, so only CONECT rescue can match
    data = PdbData(
        name=["A", "B"],
        res_name=["HCL", "HCL"],
        element=["H", "CL"],
        charge=[0, 0],
        terminated=[False, False],
        conects=[{1}, {0}],
        res_idx=[0, 0],
    )
    mismatch = ResidueMismatch(
        residue_definition=resdef,
        index_to_atomdef={0: None, 1: None},
        reason="Atom names don't match",
    )

    matches = list(
        data.rescue_partial_matches_with_conect_records(0, all_matches=[[mismatch]]),
    )

    assert len(matches) == 2
    assert matches[0] is mismatch
    assert isinstance(matches[1], ResidueMatch)
    assert matches[1].index_to_atomdef == {
        0: resdef.name_to_atom["H1"],
        1: resdef.name_to_atom["CL1"],
    }


def test_subset_matches_residue_requires_specified_vsites():
    resdef = ResidueDefinition(
        atoms=(AtomDefinition.with_defaults("H", "H", charge=1),),
        bonds=(),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HPL",
        virtual_sites=("VH",),
    )
    data = PdbData(name=["H"], element=["h"], charge=[1])
    assert not unwrap(data.subset_matches_residue([0], resdef))


def test_subset_matches_residue_requires_exactly_specified_vsites():
    resdef = ResidueDefinition(
        atoms=(AtomDefinition.with_defaults("H", "H", charge=1),),
        bonds=(),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HPL",
        virtual_sites=("VH",),
    )
    data = PdbData(
        name=["VH", "H", "VH"],
        element=["H", "H", "H"],
        charge=[0, 1, 0],
        line_no=[1, 2, 3],
    )
    assert not unwrap(data.subset_matches_residue([0, 1, 2], resdef))


def test_subset_matches_residue_loads_specified_vsites():
    resdef = ResidueDefinition(
        atoms=(AtomDefinition.with_defaults("H", "H", charge=1),),
        bonds=(),
        crosslink=None,
        linking_bond=None,
        description="",
        residue_name="HPL",
        virtual_sites=("VH",),
    )
    data = PdbData(
        name=["VH", "H"],
        element=["X", "H"],
        charge=[None, 1],
        line_no=[1, 2],
    )
    match = unwrap(data.subset_matches_residue([0, 1], resdef))
    assert match
    assert len(match.index_to_atomdef) == 1
    assert match.index_to_atomdef[1] is not None
    assert match.index_to_atomdef[1].name == "H"


def test_match_residues_loads_vicinal_disulfide(
    vicinal_disulfide_data: PdbData,
    cys_def: ResidueDefinition,
    cys_def_deprotonated_sidechain: ResidueDefinition,
):
    match1, match2, *excess_matches = (
        [p for p in residue_matches if isinstance(p, ResidueMatch)]
        for residue_matches in vicinal_disulfide_data.match_residues(
            residue_library={"CYS": [cys_def, cys_def_deprotonated_sidechain]},
            additional_definitions=[],
        )
    )
    assert len(excess_matches) == 0
    assert len(match1) == 1
    assert len(match2) == 1
    match1 = match1[0]
    match2 = match2[0]

    assert match1.crosslink_idcs is not None and match2.crosslink_idcs is not None
    sg1, sg2 = match1.crosslink_idcs
    assert match2.crosslink_idcs == (sg2, sg1)
    assert vicinal_disulfide_data.name[sg1] == "SG"
    assert vicinal_disulfide_data.name[sg2] == "SG"

    assert match1.missing_atoms == {"HXT", "HG", "OXT"}
    assert match2.missing_atoms == {"H2", "HG"}

    assert match1.expects_posterior_bond
    assert not match1.expects_prior_bond
    assert match1.expects_crosslink

    assert not match2.expects_posterior_bond
    assert match2.expects_prior_bond
    assert match2.expects_crosslink

    assert match1.residue_definition is cys_def
    assert match2.residue_definition is cys_def


def test_get_name_based_matches_one_per_residue(tmp_ccd_cache: CcdCache, pdbfn: Path):
    data = PdbData.from_file(pdbfn)
    results = list(data.get_name_based_matches(tmp_ccd_cache))
    assert len(results) == len(list(data.residue_indices))
    assert data.res_idx is not None
    assert len(list(data.residue_indices)) == len(set(data.res_idx))
    assert len(data.res_idx) == len(data.serial)
    assert sorted(set(data.res_idx)) == list(range(data.res_idx[-1] + 1))
    assert len(results) == len(set(data.res_idx))
    assert len(results) == data.res_idx[-1] + 1


def test_get_name_based_matches_subsequence_contains_noresiduedefs_when_unmatched(
    he_data: PdbData,
):
    results = list(he_data.get_name_based_matches({}))
    assert len(results) == 1
    assert len(results[0]) == 1
    assert isinstance(results[0][0], NoResidueDefinitions)


def test_filter_on_polymer_linkages_yields_all_matches_simple(
    tmp_ccd_cache: CcdCache,
    cys_data: PdbData,
):
    matches = list(cys_data.get_name_based_matches(tmp_ccd_cache))
    residue_matches = matches[0]
    results = list(
        cys_data.identify_polymer_linkages(0, [residue_matches]),
    )

    for before, after in zip(residue_matches, results):
        if isinstance(before, ResidueMatch):
            assert isinstance(after, (ResidueMatch, ResidueMismatch))
        else:
            assert type(before) is type(after)
        assert before.residue_definition == after.residue_definition


def test_filter_on_polymer_linkages_yields_all_matches(tmp_ccd_cache: CcdCache):
    from openff.toolkit.topology.pdb.chem import PEPTIDE_BOND

    from ..utils import get_test_data_path

    # Loading this PDB file with this augmented CCD cache will test all kinds
    # of residue-residue interface; see prepared_pdbs/polyglycines.py
    data = PdbData.from_file(get_test_data_path("prepared_pdbs/polyglycines.pdb"))
    matches = list(
        data.get_name_based_matches(
            tmp_ccd_cache.with_(
                [
                    ResidueDefinition.from_smiles(
                        mapped_smiles="[N-:1]([H:2])[C:3]([H:4])([H:5])[C:6](=[O:7])[O:8][H:9]",
                        atom_names={
                            1: "N",
                            2: "H",
                            3: "CA",
                            4: "HA1",
                            5: "HA2",
                            6: "C",
                            7: "O",
                            8: "OXT",
                            9: "HXT",
                        },
                        residue_name="GLY",
                        leaving_atoms=(8, 9),
                        linking_bond=PEPTIDE_BOND,
                        description="GLYCINE w/ negative formal charge on N",
                    ),
                    ResidueDefinition.from_smiles(
                        mapped_smiles="[N:1]([H:2])([H:8])[C:3]([H:4])([H:5])[C-:6]=[O:7]",
                        atom_names={
                            1: "N",
                            2: "H",
                            3: "CA",
                            4: "HA1",
                            5: "HA2",
                            6: "C",
                            7: "O",
                            8: "H2",
                        },
                        residue_name="GLY",
                        leaving_atoms=(8,),
                        linking_bond=PEPTIDE_BOND,
                        description="GLYCINE w/ negative formal charge on C",
                    ),
                ],
            ),
        ),
    )

    for residue_matches in matches:
        results = list(
            data.identify_polymer_linkages(0, [residue_matches]),
        )

        for before, after in zip(residue_matches, results):
            if isinstance(before, ResidueMatch):
                assert isinstance(after, (ResidueMatch, ResidueMismatch))
            else:
                assert type(before) is type(after)
            assert before.residue_definition == after.residue_definition


def test_filter_on_polymer_linkages_rejects_unsupported_prior_bond(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a prior bond should be rejected if neighbours do not support it"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not neighbour_match.expects_posterior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"
        },
    )
    assert this_match.expects_prior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "Bond to previous residue expected but not supported by neighbor"


def test_filter_on_polymer_linkages_rejects_prior_bond_across_ter(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a prior bond should be rejected if the previous residue is terminated"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[True] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert neighbour_match.expects_posterior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"
        },
    )
    assert this_match.expects_prior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert (
        filtered_matches[0].reason
        == "Bond to previous residue expected but cannot form polymer bond across TER record"
    )


def test_filter_on_polymer_linkages_sets_prior_bond(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a prior bond after a match expecting a posterior bond
    should set the prior_bond_indices attribute"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert neighbour_match.expects_posterior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"
        },
    )
    assert this_match.expects_prior_bond
    assert this_match.prior_bond_idcs is None

    filtered_matches = list(
        data.identify_polymer_linkages(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].prior_bond_idcs == (2, 10)


def test_filter_on_polymer_linkages_rejects_prior_bond_inconsistent_with_conect_to_undefined_residue(
    gly_def_neutral: ResidueDefinition,
):
    """A prior bond already set to one residue should not be silently replaced
    by a CONECT record to a residue without definitions"""
    n_atoms = len(gly_def_neutral.atoms)
    undefined_idx = 2 * n_atoms
    data = PdbData(
        res_name=["GLY"] * (2 * n_atoms) + ["UNL"],
        terminated=[False] * (2 * n_atoms + 1),
        conects=[set() for _ in range(2 * n_atoms + 1)],
        res_idx=[0] * n_atoms + [1] * n_atoms + [2],
    )
    # This residue's N is CONECTed to both the previous residue's C and the
    # residue without definitions
    data.conects[2] = {n_atoms}
    data.conects[n_atoms] = {2, undefined_idx}
    data.conects[undefined_idx] = {n_atoms}

    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not neighbour_match.expects_posterior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i + n_atoms: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"},
    )
    assert this_match.expects_prior_bond
    this_match.set_prior_bond(2, n_atoms)
    undefined_match = NoResidueDefinitions(
        index_to_atomdef={undefined_idx: None},
        residue_definition="UNL",
    )

    filtered_matches = list(
        data.identify_polymer_linkages(
            1,
            all_matches=[[neighbour_match], [this_match], [undefined_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].reason == "Multiple inconsistent bonds to previous residue identified"


def test_filter_on_polymer_linkages_rejects_no_prior_bond_without_molecule_start(
    gly_def_neutral: ResidueDefinition,
):
    """If the neighbours do not support starting a new molecule, a match that
    doesn't expect a prior bond should be rejected
    """
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert neighbour_match.expects_posterior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not this_match.expects_prior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "Bond to previous residue not expected but required by neighbor"


def test_filter_on_polymer_linkages_rejects_unsupported_posterior_bond(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a posterior bond should be rejected if neighbours do not support it"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not neighbour_match.expects_prior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert this_match.expects_posterior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "Bond to next residue expected but not supported by neighbor"


def test_filter_on_polymer_linkages_rejects_posterior_bond_across_ter(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a posterior bond should be rejected if the previous residue is terminated"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[True] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"
        },
    )
    assert neighbour_match.expects_prior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert this_match.expects_posterior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "Bond to next residue expected but cannot form polymer bond across TER record"


def test_filter_on_polymer_linkages_sets_posterior_bond(
    gly_def_neutral: ResidueDefinition,
):
    """A match expecting a posterior bond after a match expecting a posterior bond
    should set the posterior_bond_indices attribute"""
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name != "H2"
        },
    )
    assert neighbour_match.expects_prior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert this_match.expects_posterior_bond
    assert this_match.posterior_bond_idcs is None

    filtered_matches = list(
        data.identify_polymer_linkages(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].posterior_bond_idcs == (2, 10)


def test_filter_on_polymer_linkages_rejects_posterior_bond_inconsistent_with_conect_to_undefined_residue(
    gly_def_neutral: ResidueDefinition,
):
    """A posterior bond already set to one residue should not be silently
    replaced by a CONECT record to a residue without definitions"""
    n_atoms = len(gly_def_neutral.atoms)
    undefined_idx = 2 * n_atoms
    data = PdbData(
        res_name=["GLY"] * (2 * n_atoms) + ["UNL"],
        terminated=[False] * (2 * n_atoms + 1),
        conects=[set() for _ in range(2 * n_atoms + 1)],
        res_idx=[0] * n_atoms + [1] * n_atoms + [2],
    )
    # This residue's C is CONECTed to both the next residue's N and the
    # residue without definitions
    data.conects[2] = {n_atoms, undefined_idx}
    data.conects[n_atoms] = {2}
    data.conects[undefined_idx] = {2}

    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms) if atom.name not in {"HXT", "OXT"}},
    )
    assert this_match.expects_posterior_bond
    this_match.set_posterior_bond(2, n_atoms)
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i + n_atoms: atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not neighbour_match.expects_prior_bond
    undefined_match = NoResidueDefinitions(
        index_to_atomdef={undefined_idx: None},
        residue_definition="UNL",
    )

    filtered_matches = list(
        data.identify_polymer_linkages(
            0,
            all_matches=[[this_match], [neighbour_match], [undefined_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].reason == "Multiple inconsistent bonds to next residue identified"


def test_filter_on_polymer_linkages_rejects_no_posterior_bond_without_molecule_start(
    gly_def_neutral: ResidueDefinition,
):
    """If the neighbours do not support starting a new molecule, a match that
    doesn't expect a posterior bond should be rejected
    """
    data = PdbData(
        res_name=["GLY"] * (len(gly_def_neutral.atoms) * 2),
        terminated=[False] * (len(gly_def_neutral.atoms) * 2),
        conects=[set()] * (len(gly_def_neutral.atoms) * 2),
        res_idx=[0] * len(gly_def_neutral.atoms) + [1] * len(gly_def_neutral.atoms),
    )
    neighbour_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={
            i + len(gly_def_neutral.atoms): atom
            for i, atom in enumerate(gly_def_neutral.atoms)
            if atom.name not in {"H2"}
        },
    )
    assert neighbour_match.expects_prior_bond
    this_match = only_match(
        residue_definition=gly_def_neutral,
        index_to_atomdef={i: atom for i, atom in enumerate(gly_def_neutral.atoms)},
    )
    assert not this_match.expects_posterior_bond

    filtered_matches = list(
        data.identify_polymer_linkages(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "Bond to next residue not expected but required by neighbor"


def test_filter_on_crosslinks_sets_crosslink_indices_with_partner_first(
    cys_def: ResidueDefinition,
    vicinal_disulfide_data: PdbData,
):
    this_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            0: cys_def.name_to_atom["N"],
            1: cys_def.name_to_atom["CA"],
            2: cys_def.name_to_atom["C"],
            3: cys_def.name_to_atom["O"],
            4: cys_def.name_to_atom["CB"],
            5: cys_def.name_to_atom["SG"],
            6: cys_def.name_to_atom["H"],
            7: cys_def.name_to_atom["H2"],
            8: cys_def.name_to_atom["HA"],
            9: cys_def.name_to_atom["HB2"],
            10: cys_def.name_to_atom["HB3"],
        },
    )
    assert this_match.expects_crosslink
    neighbour_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            11: cys_def.name_to_atom["N"],
            12: cys_def.name_to_atom["CA"],
            13: cys_def.name_to_atom["C"],
            14: cys_def.name_to_atom["O"],
            15: cys_def.name_to_atom["CB"],
            16: cys_def.name_to_atom["SG"],
            17: cys_def.name_to_atom["HA"],
            18: cys_def.name_to_atom["HXT"],
            19: cys_def.name_to_atom["HB2"],
            20: cys_def.name_to_atom["HB3"],
            21: cys_def.name_to_atom["H"],
            22: cys_def.name_to_atom["OXT"],
        },
    )
    assert neighbour_match.expects_crosslink
    assert neighbour_match.crosslink_idcs is None

    filtered_matches = list(
        vicinal_disulfide_data.filter_on_crosslinks(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].crosslink_idcs == (5, 16)


def test_filter_on_crosslinks_sets_crosslink_indices_with_partner_second(
    cys_def: ResidueDefinition,
    vicinal_disulfide_data: PdbData,
):
    neighbour_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            0: cys_def.name_to_atom["N"],
            1: cys_def.name_to_atom["CA"],
            2: cys_def.name_to_atom["C"],
            3: cys_def.name_to_atom["O"],
            4: cys_def.name_to_atom["CB"],
            5: cys_def.name_to_atom["SG"],
            6: cys_def.name_to_atom["H"],
            7: cys_def.name_to_atom["H2"],
            8: cys_def.name_to_atom["HA"],
            9: cys_def.name_to_atom["HB2"],
            10: cys_def.name_to_atom["HB3"],
        },
    )
    assert neighbour_match.expects_crosslink
    this_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            11: cys_def.name_to_atom["N"],
            12: cys_def.name_to_atom["CA"],
            13: cys_def.name_to_atom["C"],
            14: cys_def.name_to_atom["O"],
            15: cys_def.name_to_atom["CB"],
            16: cys_def.name_to_atom["SG"],
            17: cys_def.name_to_atom["HA"],
            18: cys_def.name_to_atom["HXT"],
            19: cys_def.name_to_atom["HB2"],
            20: cys_def.name_to_atom["HB3"],
            21: cys_def.name_to_atom["H"],
            22: cys_def.name_to_atom["OXT"],
        },
    )
    assert this_match.expects_crosslink
    assert this_match.crosslink_idcs is None

    filtered_matches = list(
        vicinal_disulfide_data.filter_on_crosslinks(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].crosslink_idcs == (16, 5)


def test_filter_on_crosslinks_rejects_expected_crosslink_without_partner_first(
    cys_def: ResidueDefinition,
    cys_def_deprotonated_sidechain: ResidueDefinition,
    vicinal_disulfide_data: PdbData,
):
    this_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            0: cys_def.name_to_atom["N"],
            1: cys_def.name_to_atom["CA"],
            2: cys_def.name_to_atom["C"],
            3: cys_def.name_to_atom["O"],
            4: cys_def.name_to_atom["CB"],
            5: cys_def.name_to_atom["SG"],
            6: cys_def.name_to_atom["H"],
            7: cys_def.name_to_atom["H2"],
            8: cys_def.name_to_atom["HA"],
            9: cys_def.name_to_atom["HB2"],
            10: cys_def.name_to_atom["HB3"],
        },
    )
    assert this_match.expects_crosslink
    neighbour_match = only_match(
        residue_definition=cys_def_deprotonated_sidechain,
        index_to_atomdef={
            11: cys_def.name_to_atom["N"],
            12: cys_def.name_to_atom["CA"],
            13: cys_def.name_to_atom["C"],
            14: cys_def.name_to_atom["O"],
            15: cys_def.name_to_atom["CB"],
            16: cys_def.name_to_atom["SG"],
            17: cys_def.name_to_atom["HA"],
            18: cys_def.name_to_atom["HXT"],
            19: cys_def.name_to_atom["HB2"],
            20: cys_def.name_to_atom["HB3"],
            21: cys_def.name_to_atom["H"],
            22: cys_def.name_to_atom["OXT"],
        },
    )
    assert not neighbour_match.expects_crosslink
    assert neighbour_match.crosslink_idcs is None

    filtered_matches = list(
        vicinal_disulfide_data.filter_on_crosslinks(
            0,
            all_matches=[[this_match], [neighbour_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "crosslink expected but no matching crosslink partner could be found"


def test_filter_on_crosslinks_rejects_expected_crosslink_without_partner_second(
    cys_def: ResidueDefinition,
    cys_def_deprotonated_sidechain: ResidueDefinition,
    vicinal_disulfide_data: PdbData,
):
    neighbour_match = only_match(
        residue_definition=cys_def_deprotonated_sidechain,
        index_to_atomdef={
            0: cys_def.name_to_atom["N"],
            1: cys_def.name_to_atom["CA"],
            2: cys_def.name_to_atom["C"],
            3: cys_def.name_to_atom["O"],
            4: cys_def.name_to_atom["CB"],
            5: cys_def.name_to_atom["SG"],
            6: cys_def.name_to_atom["H"],
            7: cys_def.name_to_atom["H2"],
            8: cys_def.name_to_atom["HA"],
            9: cys_def.name_to_atom["HB2"],
            10: cys_def.name_to_atom["HB3"],
        },
    )
    assert not neighbour_match.expects_crosslink
    this_match = only_match(
        residue_definition=cys_def,
        index_to_atomdef={
            11: cys_def.name_to_atom["N"],
            12: cys_def.name_to_atom["CA"],
            13: cys_def.name_to_atom["C"],
            14: cys_def.name_to_atom["O"],
            15: cys_def.name_to_atom["CB"],
            16: cys_def.name_to_atom["SG"],
            17: cys_def.name_to_atom["HA"],
            18: cys_def.name_to_atom["HXT"],
            19: cys_def.name_to_atom["HB2"],
            20: cys_def.name_to_atom["HB3"],
            21: cys_def.name_to_atom["H"],
            22: cys_def.name_to_atom["OXT"],
        },
    )
    assert this_match.expects_crosslink
    assert this_match.crosslink_idcs is None

    filtered_matches = list(
        vicinal_disulfide_data.filter_on_crosslinks(
            1,
            all_matches=[[neighbour_match], [this_match]],
        ),
    )

    assert len(filtered_matches) == 1
    assert isinstance(filtered_matches[0], ResidueMismatch)
    assert filtered_matches[0].index_to_atomdef == this_match.index_to_atomdef
    assert filtered_matches[0].reason == "crosslink expected but no matching crosslink partner could be found"


def test_can_parse_cif(pdbxfn: Path):
    with open(pdbxfn) as f:
        data = PdbData.parse_cif(f.readlines())
    assert isinstance(data, PdbData)
    assert data.cryst1_a == 1.0
    assert data.cryst1_b == 1.0
    assert data.cryst1_c == 1.0
    assert data.cryst1_alpha == 90.0
    assert data.cryst1_beta == 90.0
    assert data.cryst1_gamma == 90.0

    assert len(data.line_no) == 16720
    assert len(data.model) == 16720
    assert len(data.serial) == 16720
    assert len(data.name) == 16720
    assert len(data.alt_loc) == 16720
    assert len(data.res_name) == 16720
    assert len(data.chain_id) == 16720
    assert len(data.res_seq) == 16720
    assert len(data.i_code) == 16720
    assert len(data.x) == 16720
    assert len(data.y) == 16720
    assert len(data.z) == 16720
    assert len(data.occupancy) == 16720
    assert len(data.temp_factor) == 16720
    assert len(data.element) == 16720
    assert len(data.charge) == 16720
    assert len(data.terminated) == 16720
    assert len(data.conects) == 16720

    assert data.line_no == list(range(2077, 18797))

    assert sum(1 for _ in data.residue_indices) == 34


class TestInferElementsFromNames:
    @pytest.mark.parametrize(
        ("name", "element"),
        [
            ("C1", "C"),
            ("O", "O"),
            ("1HB", "H"),
            ("N2", "N"),
            ("S", "S"),
            ("P", "P"),
            ("CL3", "Cl"),
            ("BR", "Br"),
            ("XX1", ""),
        ],
    )
    def test_polyatomic_names(self, name: str, element: str):
        lines = [
            pdb_atom_line(1, "C9", "UNL", 1, (0.0, 0.0, 0.0), record="HETATM"),
            pdb_atom_line(2, name, "UNL", 1, (1.5, 0.0, 0.0), record="HETATM"),
        ]
        data = PdbData.parse_pdb(lines)

        data.infer_elements_from_names()

        assert data.element == ["C", element]

    @pytest.mark.parametrize(
        ("name", "element"),
        [
            ("NA", "Na"),
            ("Na+", "Na"),
            ("CL", "Cl"),
            ("K", "K"),
            ("ZN", "Zn"),
            ("CA", "Ca"),
            ("SOD", ""),
            ("POT", ""),
        ],
    )
    def test_monatomic_names(self, name: str, element: str):
        data = PdbData.parse_pdb([pdb_atom_line(1, name, name[:3], 1, (0.0, 0.0, 0.0), record="HETATM")])

        data.infer_elements_from_names()

        assert data.element == [element]

    def test_ca_in_amino_acid_and_calcium_ion(self):
        lines = [
            pdb_atom_line(1, "N", "ALA", 1, (0.0, 0.0, 0.0)),
            pdb_atom_line(2, "CA", "ALA", 1, (1.5, 0.0, 0.0)),
            pdb_atom_line(3, "C", "ALA", 1, (2.0, 1.4, 0.0)),
            pdb_atom_line(4, "O", "ALA", 1, (1.3, 2.4, 0.0)),
            pdb_atom_line(5, "CB", "ALA", 1, (2.0, -0.7, 1.2)),
            pdb_atom_line(6, "CA", "CA", 2, (8.0, 8.0, 8.0), chain_id="B", record="HETATM"),
        ]
        data = PdbData.parse_pdb(lines)

        data.infer_elements_from_names()

        assert data.element == ["N", "C", "C", "O", "C", "Ca"]

    def test_keeps_existing_elements(self):
        lines = [
            pdb_atom_line(1, "N", "ALA", 1, (0.0, 0.0, 0.0)),
            pdb_atom_line(2, "CA", "ALA", 1, (1.5, 0.0, 0.0), element="Ca"),
            pdb_atom_line(3, "C", "ALA", 1, (2.0, 1.4, 0.0)),
        ]
        data = PdbData.parse_pdb(lines)

        data.infer_elements_from_names()

        assert data.element == ["N", "Ca", "C"]


class TestInferCrosslinksFromCoordinates:
    @staticmethod
    def sulfur_indices(data: PdbData) -> tuple[int, int]:
        first, second = (i for i, name in enumerate(data.name) if name == "SG")
        return first, second

    def test_bonds_cysteines_missing_their_leaving_atoms(self, cys_def: ResidueDefinition):
        data = PdbData.parse_pdb(cysteine_pair_pdblines("CYS", sulfur_distance=2.05))

        data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})

        first, second = self.sulfur_indices(data)
        assert data.conects[first] == {second}
        assert data.conects[second] == {first}
        assert sum(len(bonded) for bonded in data.conects) == 2

    def test_skips_sulfurs_beyond_bonding_distance(self, cys_def: ResidueDefinition):
        data = PdbData.parse_pdb(cysteine_pair_pdblines("CYS", sulfur_distance=3.0))

        data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})

        assert all(len(bonded) == 0 for bonded in data.conects)

    @pytest.mark.parametrize("chains_with_hg", [{"A", "B"}, {"B"}])
    def test_skips_residues_with_leaving_atoms_present(
        self,
        cys_def: ResidueDefinition,
        chains_with_hg: set[str],
    ):
        lines = [
            line
            for line in cysteine_pair_pdblines("CYS", sulfur_distance=2.05, keep_hg=True)
            if not (line[12:16].strip() == "HG" and line[21] not in chains_with_hg)
        ]
        data = PdbData.parse_pdb(lines)

        data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})

        assert all(len(bonded) == 0 for bonded in data.conects)

    def test_skips_residues_with_leaving_atom_synonyms_present(self):
        lines = [
            line.replace(" HG ", " HG1") if line.startswith("ATOM") and line[21] == "B" else line
            for line in cysteine_pair_pdblines("CYS", sulfur_distance=2.05, keep_hg=True)
            if not (line[12:16].strip() == "HG" and line[21] == "A")
        ]
        data = PdbData.parse_pdb(lines)
        assert "HG1" in data.name

        data.infer_crosslinks_from_coordinates(STD_CCD_CACHE.with_charmm_names())

        assert all(len(bonded) == 0 for bonded in data.conects)

    def test_existing_conect_records_take_precedence(self, cys_def: ResidueDefinition):
        lines = cysteine_pair_pdblines("CYS", sulfur_distance=2.05)
        data = PdbData.parse_pdb([*lines[:-1], "CONECT    5    6", "CONECT    6    5", "END"])
        first, second = self.sulfur_indices(data)
        assert data.conects[first] == {data.name.index("CB")}

        data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})

        assert data.conects[first] == {data.name.index("CB")}
        assert data.conects[second] == set()

    def test_skips_atoms_in_the_same_residue(self, cys_def: ResidueDefinition):
        """A residue with two atoms named as its crosslinking atom is not bonded to itself"""
        sg_with_synonym_def = cys_def.replace(
            atoms=[atom.replace(synonyms=["SX"]) if atom.name == "SG" else atom for atom in cys_def.atoms],
        )
        lines = [
            pdb_atom_line(1, "SG", "CYS", 1, (0.0, 0.0, 0.0), "S"),
            pdb_atom_line(2, "SX", "CYS", 1, (2.05, 0.0, 0.0), "S"),
        ]
        data = PdbData.parse_pdb(lines)

        data.infer_crosslinks_from_coordinates({"CYS": [sg_with_synonym_def]})

        assert all(len(bonded) == 0 for bonded in data.conects)

    def test_skips_atoms_in_different_models(self, cys_def: ResidueDefinition):
        lines = cysteine_pair_pdblines("CYS", sulfur_distance=2.05)[:-1]
        first_model = [line for line in lines if line[21] == "A"]
        second_model = [line for line in lines if line[21] == "B"]
        data = PdbData.parse_pdb(
            ["MODEL        1", *first_model, "ENDMDL", "MODEL        2", *second_model, "ENDMDL", "END"],
        )

        data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})

        assert all(len(bonded) == 0 for bonded in data.conects)

    def test_skips_incompatible_crosslinks(self, cys_def: ResidueDefinition):
        one_way_def = dataclasses.replace(cys_def, crosslink=BondDefinition.with_defaults("SG", "NZ"))
        data = PdbData.parse_pdb(cysteine_pair_pdblines("CYS", sulfur_distance=2.05))

        data.infer_crosslinks_from_coordinates({"CYS": [one_way_def]})

        assert all(len(bonded) == 0 for bonded in data.conects)

    def test_raises_when_ambiguous(self, cys_def: ResidueDefinition):
        lines = [
            pdb_atom_line(1, "SG", "CYS", 1, (0.0, 0.0, 0.0), "S"),
            pdb_atom_line(2, "SG", "CYS", 2, (2.1, 0.0, 0.0), "S"),
            pdb_atom_line(3, "SG", "CYS", 3, (1.05, 1.8, 0.0), "S"),
        ]
        data = PdbData.parse_pdb(lines)

        with pytest.raises(PabloError, match="unambiguously"):
            data.infer_crosslinks_from_coordinates({"CYS": [cys_def]})
