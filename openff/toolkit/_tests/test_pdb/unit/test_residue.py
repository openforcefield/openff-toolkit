import pytest
from openff.toolkit import Molecule

from openff.pablo._tests.utils import get_test_data_path
from openff.pablo._utils import unwrap
from openff.pablo.ccd._ccdcache import CcdCache
from openff.pablo.chem import DISULFIDE_BOND, PEPTIDE_BOND
from openff.pablo.exceptions import PabloError, ResidueValidationError
from openff.pablo.residue import (
    AtomDefinition,
    BondDefinition,
    _Linkages,
    ResidueDefinition,
    _skip_residue_definition_validation,
)


class TestBondDefinition:
    def test_flipped(self):
        assert (
            BondDefinition.with_defaults("H1", "H2")
            == BondDefinition.with_defaults("H2", "H1").flipped()
        )

    def test_replace_atom1(self):
        with _skip_residue_definition_validation():
            replaced = PEPTIDE_BOND.replace(atom1="CO")

        assert PEPTIDE_BOND.atom1 == "C"
        assert replaced.atom1 == "CO"
        assert PEPTIDE_BOND.atom2 == replaced.atom2
        assert PEPTIDE_BOND.order == replaced.order
        assert PEPTIDE_BOND.aromatic == replaced.aromatic
        assert PEPTIDE_BOND.stereo == replaced.stereo

    def test_replace_atom2(self):
        with _skip_residue_definition_validation():
            replaced = PEPTIDE_BOND.replace(atom2="NH")

        assert PEPTIDE_BOND.atom2 == "N"
        assert replaced.atom2 == "NH"
        assert PEPTIDE_BOND.atom1 == replaced.atom1
        assert PEPTIDE_BOND.order == replaced.order
        assert PEPTIDE_BOND.aromatic == replaced.aromatic
        assert PEPTIDE_BOND.stereo == replaced.stereo


class TestLinkages:
    @pytest.mark.parametrize(
        ("prior", "crosslink", "posterior", "report"),
        [
            (True, True, True, "←×→"),
            (True, True, False, "←×·"),
            (True, False, True, "←·→"),
            (False, False, True, "··→"),
            (False, False, False, "···"),
        ],
    )
    def test_report(
        self,
        prior: bool,
        crosslink: bool,
        posterior: bool,
        report: str,
    ):
        linkages = _Linkages(
            prior=prior,
            posterior=posterior,
            crosslink=crosslink,
            leavers=frozenset(),
        )
        assert linkages.report() == report


class TestResidueDefinition:
    @pytest.fixture
    def cys_mapped_smiles(self) -> str:
        return r"[N:1]([C@@:2]([C:5]([S:6][H:13])([H:11])[H:12])([C:3]([O:7][H:14])=[O:4])[H:10])([H:8])[H:9]"

    @pytest.fixture
    def cys_mapped_atomnames(self) -> dict[int, str]:
        return {
            1: "N",
            2: "CA",
            3: "C",
            4: "O",
            5: "CB",
            6: "SG",
            7: "OXT",
            8: "H",
            9: "H2",
            10: "HA",
            11: "HB2",
            12: "HB3",
            13: "HG",
            14: "HXT",
        }

    def test_replace_residue_name(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(residue_name="CYX")

        assert cys_def.residue_name == "CYS"
        assert replaced.residue_name == "CYX"
        assert cys_def.atoms == replaced.atoms
        assert cys_def.bonds == replaced.bonds
        assert cys_def.description == replaced.description
        assert cys_def.crosslink == replaced.crosslink
        assert cys_def.linking_bond == replaced.linking_bond

    def test_replace_atoms(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(atoms=())

        assert cys_def.atoms != ()
        assert replaced.atoms == ()
        assert cys_def.bonds == replaced.bonds
        assert cys_def.description == replaced.description
        assert cys_def.crosslink == replaced.crosslink
        assert cys_def.linking_bond == replaced.linking_bond
        assert cys_def.residue_name == replaced.residue_name

    def test_replace_bonds(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(bonds=())

        assert cys_def.bonds != ()
        assert replaced.bonds == ()
        assert cys_def.atoms == replaced.atoms
        assert cys_def.description == replaced.description
        assert cys_def.crosslink == replaced.crosslink
        assert cys_def.linking_bond == replaced.linking_bond
        assert cys_def.residue_name == replaced.residue_name

    def test_replace_description(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(description="Hello there")

        assert replaced.description == "Hello there"
        assert cys_def.description == "CYSTEINE"
        assert cys_def.atoms == replaced.atoms
        assert cys_def.bonds == replaced.bonds
        assert cys_def.crosslink == replaced.crosslink
        assert cys_def.linking_bond == replaced.linking_bond
        assert cys_def.residue_name == replaced.residue_name

    def test_replace_crosslink(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(crosslink=PEPTIDE_BOND)

        assert replaced.crosslink == PEPTIDE_BOND
        assert cys_def.crosslink == DISULFIDE_BOND
        assert cys_def.atoms == replaced.atoms
        assert cys_def.bonds == replaced.bonds
        assert cys_def.description == replaced.description
        assert cys_def.linking_bond == replaced.linking_bond
        assert cys_def.residue_name == replaced.residue_name

    def test_replace_linking_bond(self, cys_def: ResidueDefinition):
        with _skip_residue_definition_validation():
            replaced = cys_def.replace(linking_bond=DISULFIDE_BOND)

        assert replaced.linking_bond == DISULFIDE_BOND
        assert cys_def.linking_bond == PEPTIDE_BOND
        assert cys_def.atoms == replaced.atoms
        assert cys_def.bonds == replaced.bonds
        assert cys_def.description == replaced.description
        assert cys_def.crosslink == replaced.crosslink
        assert cys_def.residue_name == replaced.residue_name

    def test_from_molecule(
        self,
        cys_def: ResidueDefinition,
        cys_mapped_smiles: str,
        cys_mapped_atomnames: dict[int, str],
    ):
        cysteine = Molecule.from_mapped_smiles(cys_mapped_smiles)
        for i, atom in enumerate(cysteine.atoms, start=1):
            atom.name = cys_mapped_atomnames[i]
            if i in {7, 14, 13, 9}:
                atom.metadata["leaving_atom"] = True

        from_molecule = ResidueDefinition.from_molecule(
            cysteine,
            "CYS",
            linking_bond=PEPTIDE_BOND,
            crosslink=DISULFIDE_BOND,
            description="CYSTEINE",
        )
        assert from_molecule == cys_def

    def test_from_capped_molecule(
        self,
        cys_def: ResidueDefinition,
        cys_mapped_smiles: str,
        cys_mapped_atomnames: dict[int, str],
    ):
        cysteine = Molecule.from_mapped_smiles(cys_mapped_smiles)
        for i, atom in enumerate(cysteine.atoms, start=1):
            atom.name = cys_mapped_atomnames[i]

        from_molecule = ResidueDefinition.from_capped_molecule(
            cysteine,
            residue_name="CYS",
            leaving_atom_indices={6, 13, 12, 8},
            linking_bond=PEPTIDE_BOND,
            crosslink=DISULFIDE_BOND,
            description="CYSTEINE",
        )
        assert from_molecule == cys_def

    def test_from_smiles(
        self,
        cys_def: ResidueDefinition,
        cys_mapped_smiles: str,
        cys_mapped_atomnames: dict[int, str],
    ):
        cys_from_smiles = ResidueDefinition.from_smiles(
            residue_name="CYS",
            mapped_smiles=cys_mapped_smiles,
            atom_names=cys_mapped_atomnames,
            leaving_atoms={7, 14, 13, 9},
            crosslink=DISULFIDE_BOND,
            linking_bond=PEPTIDE_BOND,
            description="CYSTEINE",
        )
        assert cys_from_smiles == cys_def

    def test_from_smiles_raises_on_bad_atom_names(
        self,
        cys_def: ResidueDefinition,
        cys_mapped_smiles: str,
        cys_mapped_atomnames: dict[int, str],
    ):
        # Missing atom name
        atom_names = {k: v for k, v in cys_mapped_atomnames.items() if k != 5}
        with pytest.raises(ValueError):
            ResidueDefinition.from_smiles(
                residue_name="CYS",
                mapped_smiles=cys_mapped_smiles,
                atom_names=atom_names,
                leaving_atoms={7, 14, 13, 9},
                crosslink=DISULFIDE_BOND,
                linking_bond=PEPTIDE_BOND,
                description="CYSTEINE",
            )

    def test_leaving_atoms_must_be_associated_with_bond(
        self,
        cys_mapped_smiles: str,
        cys_mapped_atomnames: dict[int, str],
    ):
        kwargs = dict(
            residue_name="CCL",
            mapped_smiles=cys_mapped_smiles,
            atom_names=cys_mapped_atomnames,
            crosslink=DISULFIDE_BOND,
            linking_bond=PEPTIDE_BOND,
            description="CYSTEINE",
        )
        ResidueDefinition.from_smiles(**kwargs)  # type:ignore[arg]
        ResidueDefinition.from_smiles(**kwargs, leaving_atoms={7, 14, 13, 9})  # type:ignore[arg]
        with pytest.raises(ValueError):
            ResidueDefinition.from_smiles(**kwargs, leaving_atoms=[14])  # type:ignore[arg]

    def test_clashing_names_forbidden(self):
        with pytest.raises(ValueError):
            ResidueDefinition(
                residue_name="HHG",
                atoms=(
                    AtomDefinition.with_defaults("H", "H"),
                    AtomDefinition.with_defaults("H", "H"),
                ),
                bonds=(),
                linking_bond=None,
                crosslink=None,
                description="",
                virtual_sites=(),
            )

    def test_to_openff_molecule(
        self,
        cys_def: ResidueDefinition,
        cys_mapped_smiles: str,
    ):
        cys_molecule = Molecule.from_mapped_smiles(cys_mapped_smiles)
        assert cys_def.to_openff_molecule() == cys_molecule

    @pytest.mark.parametrize(
        "resdef_fixture",
        [
            "hoh_def",  # no linking bond or crosslink
            "hoh_def_with_synonyms",
            "cys_def",  # linking bond and crosslink
        ],
    )
    def test_to_openff_molecule_roundtrip(
        self,
        resdef_fixture: str,
        request: pytest.FixtureRequest,
    ):
        resdef: ResidueDefinition = request.getfixturevalue(resdef_fixture)
        roundtripped = ResidueDefinition.from_molecule(resdef.to_openff_molecule())
        assert roundtripped == resdef

    def test_to_openff_molecule_roundtrip_ccd(self, tmp_ccd_cache: CcdCache):
        for resdef in tmp_ccd_cache["ALA"]:
            roundtripped = ResidueDefinition.from_molecule(resdef.to_openff_molecule())
            assert roundtripped == resdef

    def test_to_openff_molecule_anon_roundtrip(self, cys_def: ResidueDefinition):
        molecule = cys_def.to_openff_molecule()
        anon_def = ResidueDefinition.anon_from_molecule(molecule)

        assert anon_def.is_anonymous
        assert anon_def.linking_bond == PEPTIDE_BOND
        assert anon_def.crosslink == DISULFIDE_BOND
        assert anon_def.description == cys_def.description

        # Atoms in the linking bond and crosslink keep their names; all other
        # names are replaced by molecule indices
        assert [atom.name for atom in anon_def.atoms] == [
            atom.name if atom.name in {"N", "C", "SG"} else str(i)
            for i, atom in enumerate(cys_def.atoms)
        ]

        # Apart from names, the chemistry is unchanged
        index_to_name = {str(i): atom.name for i, atom in enumerate(cys_def.atoms)}
        renamed = anon_def.replace(
            atoms=[
                atom.replace(name=index_to_name.get(atom.name, atom.name))
                for atom in anon_def.atoms
            ],
            bonds=[
                bond.replace(
                    atom1=index_to_name.get(bond.atom1, bond.atom1),
                    atom2=index_to_name.get(bond.atom2, bond.atom2),
                )
                for bond in anon_def.bonds
            ],
        )
        assert renamed._is_isomorphic_to(cys_def)

        # Leaving atoms are assigned to the same bonds as in the original
        assert {
            index_to_name.get(name, name) for name in anon_def._prior_bond_leaving_atoms
        } == cys_def._prior_bond_leaving_atoms
        assert {
            index_to_name.get(name, name)
            for name in anon_def._posterior_bond_leaving_atoms
        } == cys_def._posterior_bond_leaving_atoms
        assert {
            index_to_name.get(name, name) for name in anon_def._crosslink_leaving_atoms
        } == cys_def._crosslink_leaving_atoms

    def test_anon_from_molecule_duplicate_linking_atom_name_raises(
        self,
        cys_def: ResidueDefinition,
    ):
        molecule = cys_def.to_openff_molecule()
        unwrap(atom for atom in molecule.atoms if atom.name == "CB").name = "C"

        with pytest.raises(
            ResidueValidationError,
            match="Multiple atoms with linking atom name 'C'",
        ):
            ResidueDefinition.anon_from_molecule(molecule)

    # cys_def has 14 atoms; SG (index 5) is the crosslink atom
    @pytest.mark.parametrize(
        ("renames", "linking_bond", "expected_names"),
        [
            pytest.param(
                {"N": "4"},
                BondDefinition.with_defaults("C", "4"),
                {0: "4", 2: "C", 4: "14", 5: "SG"},
                id="clashes_with_index",
            ),
            pytest.param(
                {},
                BondDefinition.with_defaults("C", "4"),
                {2: "C", 4: "14", 5: "SG"},
                id="absent_atom_clashes_with_index",
            ),
            pytest.param(
                {},
                BondDefinition.with_defaults("3", "4"),
                {3: "14", 4: "15", 5: "SG"},
                id="two_clashes",
            ),
            pytest.param(
                {},
                BondDefinition.with_defaults("4", "14"),
                {4: "15", 5: "SG"},
                id="replacement_skips_linking_atom_name",
            ),
        ],
    )
    def test_anon_from_molecule_index_names_skip_linking_atom_names(
        self,
        cys_def: ResidueDefinition,
        renames: dict[str, str],
        linking_bond: BondDefinition,
        expected_names: dict[int, str],
    ):
        molecule = cys_def.to_openff_molecule()
        for atom in molecule.atoms:
            atom.name = renames.get(atom.name, atom.name)
        molecule.properties["linking_bond"] = linking_bond

        anon_def = ResidueDefinition.anon_from_molecule(molecule)

        assert [atom.name for atom in anon_def.atoms] == [
            expected_names.get(i, str(i)) for i in range(len(cys_def.atoms))
        ]

    def test_anon_from_molecule_overwrites_duplicate_names(
        self,
        cys_def: ResidueDefinition,
    ):
        molecule = cys_def.to_openff_molecule()
        for atom in molecule.atoms:
            if atom.symbol == "H":
                atom.name = "H"

        anon_def = ResidueDefinition.anon_from_molecule(molecule)

        assert [atom.name for atom in anon_def.atoms] == [
            atom.name if atom.name in {"N", "C", "SG"} else str(i)
            for i, atom in enumerate(cys_def.atoms)
        ]

    @pytest.mark.parametrize("residue_name", ["ACE", "DA"])
    def test_anon_from_molecule_absent_linking_atom(
        self,
        tmp_ccd_cache: CcdCache,
        residue_name: str,
    ):
        """Caps and 5' nucleotides may lack one of their linking bond's atoms"""
        for resdef in tmp_ccd_cache[residue_name]:
            anon_def = ResidueDefinition.anon_from_molecule(
                resdef.to_openff_molecule(),
            )
            assert anon_def.linking_bond == resdef.linking_bond
            assert anon_def._can_form_prior_bond == resdef._can_form_prior_bond
            assert anon_def._can_form_posterior_bond == resdef._can_form_posterior_bond

    def test_name_to_atom(self, hoh_def_with_synonyms: ResidueDefinition):
        assert (
            hoh_def_with_synonyms.name_to_atom["O"]
            == hoh_def_with_synonyms.name_to_atom["O1"]
        )
        assert (
            hoh_def_with_synonyms.name_to_atom["H1"]
            == hoh_def_with_synonyms.name_to_atom["HA"]
        )
        assert (
            hoh_def_with_synonyms.name_to_atom["H2"]
            == hoh_def_with_synonyms.name_to_atom["HB"]
        )
        assert hoh_def_with_synonyms.name_to_atom["O1"].symbol == "O"
        assert hoh_def_with_synonyms.name_to_atom["HA"].symbol == "H"
        assert hoh_def_with_synonyms.name_to_atom["HB"].symbol == "H"
        assert hoh_def_with_synonyms.name_to_atom["O1"].name == "O"
        assert hoh_def_with_synonyms.name_to_atom["HA"].name == "H1"
        assert hoh_def_with_synonyms.name_to_atom["HB"].name == "H2"

    def test_atom_bonded_to(self, hoh_def: ResidueDefinition):
        assert set(hoh_def.atoms_bonded_to("O")) == {"H1", "H2"}
        assert set(hoh_def.atoms_bonded_to("H1")) == {"O"}
        assert set(hoh_def.atoms_bonded_to("H2")) == {"O"}

    @pytest.mark.parametrize(
        ("bond_name", "leaving_atoms"),
        [
            ("prior_bond", {"H2"}),
            ("posterior_bond", {"OXT", "HXT"}),
            ("crosslink", {"HG"}),
        ],
    )
    def test_leaving_atom_props(
        self,
        cys_def: ResidueDefinition,
        bond_name: str,
        leaving_atoms: set[str],
    ):
        assert getattr(cys_def, f"_{bond_name}_leaving_atoms") == leaving_atoms

    def test_prior_bond_linking_atom(
        self,
        cys_def: ResidueDefinition,
    ):
        assert cys_def._prior_bond_linking_atom == "N"

    def test_posterior_bond_linking_atom(
        self,
        cys_def: ResidueDefinition,
    ):
        assert cys_def._posterior_bond_linking_atom == "C"

    def test_is_isomorphic_to(
        self,
        cys_def: ResidueDefinition,
        cys_def_deprotonated_sidechain: ResidueDefinition,
    ):
        assert cys_def._is_isomorphic_to(cys_def)
        cys_def_shuffled_atoms = cys_def.replace(
            atoms=cys_def.atoms[5:] + cys_def.atoms[:5],
        )
        cys_def_shuffled_bonds = cys_def.replace(
            bonds=cys_def.bonds[5:] + cys_def.bonds[:5],
        )
        assert cys_def._is_isomorphic_to(cys_def_shuffled_atoms)
        assert cys_def != cys_def_shuffled_atoms
        assert cys_def._is_isomorphic_to(cys_def_shuffled_bonds)
        assert cys_def != cys_def_shuffled_bonds
        assert not cys_def._is_isomorphic_to(cys_def_deprotonated_sidechain)

    def test_deprotonated_at_cooh(self):
        cooh = ResidueDefinition.from_smiles(
            "[H:1][C:2](=[O:3])[O:4][H:5]",
            {1: "HC", 2: "C", 3: "O", 4: "OH", 5: "HO"},
            "COOH",
        )
        coo = ResidueDefinition.from_smiles(
            "[H:1][C:2](=[O:3])[O-:4]",
            {1: "HC", 2: "C", 3: "O", 4: "OH"},
            "COO",
        )

        assert cooh.deprotonated_at("HO")._is_isomorphic_to(coo)

    def test_protonated_at_cooh(self):
        cooh = ResidueDefinition.from_smiles(
            "[H:1][C:2](=[O:3])[O:4][H:5]",
            {1: "HC", 2: "C", 3: "O", 4: "OH", 5: "HO"},
            "COOH",
        )
        coo = ResidueDefinition.from_smiles(
            "[H:1][C:2](=[O:3])[O-:4]",
            {1: "HC", 2: "C", 3: "O", 4: "OH"},
            "COO",
        )

        assert coo.protonated_at("OH", "HO")._is_isomorphic_to(cooh)

    def test_protonated_at_oh(self):
        hydroxide_ion = ResidueDefinition(
            atoms=(
                AtomDefinition.with_defaults("O", "O", charge=-1),
                AtomDefinition.with_defaults("H1", "H"),
            ),
            bonds=(BondDefinition.with_defaults("H1", "O"),),
            crosslink=None,
            linking_bond=None,
            description="HYDROXIDE ION",
            residue_name="OH-",
            virtual_sites=(),
        )
        water_from_hydroxide = hydroxide_ion.protonated_at("O", "H2")
        assert water_from_hydroxide.to_openff_molecule().is_isomorphic_with(
            Molecule.from_smiles("O"),
        )

    def test_protonated_at_fails_on_synonym_clash(self):
        oh_resdef = ResidueDefinition(
            atoms=(
                AtomDefinition.with_defaults("O", "O", charge=-1),
                AtomDefinition.with_defaults("H1", "H", synonyms=["H2"]),
            ),
            bonds=(BondDefinition.with_defaults("H1", "O"),),
            crosslink=None,
            linking_bond=None,
            description="HYDROXIDE ION",
            residue_name="OH-",
            virtual_sites=(),
        )
        assert "H2" in oh_resdef.name_to_atom
        with pytest.raises(ValueError):
            oh_resdef.protonated_at("O", "H2")

    @pytest.mark.parametrize("ignore_synonym_clashes", [True, False])
    def test_protonated_at_fails_on_canonical_clash(
        self,
        ignore_synonym_clashes: bool,
    ):
        with pytest.raises(ValueError):
            ResidueDefinition(
                atoms=(
                    AtomDefinition.with_defaults("O", "O", charge=-1),
                    AtomDefinition.with_defaults("H", "H"),
                ),
                bonds=(BondDefinition.with_defaults("H", "O"),),
                crosslink=None,
                linking_bond=None,
                description="HYDROXIDE ION",
                residue_name="OH-",
                virtual_sites=(),
            ).protonated_at("O", "H", ignore_synonym_clashes=ignore_synonym_clashes)

    def test_deprotonated_at_cys_sidechain(
        self,
        cys_def: ResidueDefinition,
        cys_def_deprotonated_sidechain: ResidueDefinition,
    ):
        assert cys_def.deprotonated_at("HG")._is_isomorphic_to(
            cys_def_deprotonated_sidechain,
        )

    def test_deprotonated_at_gly_backbones(
        self,
        gly_def_neutral: ResidueDefinition,
        gly_def_zwitterionic: ResidueDefinition,
    ):
        assert gly_def_neutral.deprotonated_at("HXT")._is_isomorphic_to(
            gly_def_zwitterionic.deprotonated_at("H3"),
        )

    def test_protonated_at_gly_backbones(
        self,
        gly_def_neutral: ResidueDefinition,
        gly_def_zwitterionic: ResidueDefinition,
    ):
        assert gly_def_neutral.protonated_at("N", "H3")._is_isomorphic_to(
            gly_def_zwitterionic.protonated_at("OXT", "HXT"),
        )

    def test_vary_protonation_gly_backbones(
        self,
        gly_def_neutral: ResidueDefinition,
        gly_def_zwitterionic: ResidueDefinition,
    ):
        from_neutral = sorted(
            gly_def_neutral.vary_protonation(
                acidic=["HXT"],
                basic=[("N", "H3")],
            ),
            key=lambda resdef: sorted([atom.name for atom in resdef.atoms]),
        )
        from_zwitterionic = sorted(
            gly_def_zwitterionic.vary_protonation(
                acidic=["H3"],
                basic=[("OXT", "HXT")],
            ),
            key=lambda resdef: sorted([atom.name for atom in resdef.atoms]),
        )

        assert len(from_neutral) == 4
        assert len(from_zwitterionic) == 4

        for resdef_from_neutral, resdef_from_zwitterionic in zip(
            from_neutral,
            from_zwitterionic,
        ):
            assert resdef_from_zwitterionic._is_isomorphic_to(resdef_from_neutral)

    def test_virtual_sites_clash_with_names(self):
        with pytest.raises(ValueError, match="Virtual sites may not clash"):
            ResidueDefinition.from_smiles(
                "[H+:1]",
                atom_names={1: "H"},
                virtual_sites=["H"],
                residue_name="HPS",
            )

    def test_virtual_sites_clash_with_synonyms(self):
        resdef = ResidueDefinition.from_smiles(
            "[H+:1]",
            atom_names={1: "H"},
            virtual_sites=["EP"],
            residue_name="HPS",
        )
        with pytest.raises(ValueError, match="Virtual sites may not clash"):
            resdef.with_synonyms({"H": ["EP"]})

    def test_anon_from_sdf(self):
        sdf_path = get_test_data_path("3ip9_dye_trimmed.sdf")
        mol = Molecule.from_file(sdf_path, "SDF")
        resdef = ResidueDefinition.anon_from_sdf(sdf_path)
        assert resdef.to_openff_molecule() == mol

    def test_leaving_fragment_of_core_atom(self, cys_def: ResidueDefinition):
        assert sorted(cys_def._leaving_fragment_of("SG")) == ["HG"]
        assert sorted(cys_def._leaving_fragment_of("N")) == ["H2"]
        assert sorted(cys_def._leaving_fragment_of("C")) == ["HXT", "OXT"]

    def test_leaving_fragment_with_leaving_atom(self, cys_def: ResidueDefinition):
        assert sorted(cys_def._leaving_fragment_with("HG")) == ["HG"]
        assert sorted(cys_def._leaving_fragment_with("H2")) == ["H2"]
        assert sorted(cys_def._leaving_fragment_with("OXT")) == ["HXT", "OXT"]
        assert sorted(cys_def._leaving_fragment_with("HXT")) == ["HXT", "OXT"]

    def test_leaving_fragment_with_core_atom(self, cys_def: ResidueDefinition):
        with pytest.raises(PabloError, match="not a leaving atom"):
            cys_def._leaving_fragment_with("SG")

    def test_leaving_fragment_of_leaving_linking_atom(
        self,
        leaving_linking_atom_def: ResidueDefinition,
    ):
        assert sorted(leaving_linking_atom_def._leaving_fragment_of("O1")) == ["HO1"]
        assert sorted(leaving_linking_atom_def._leaving_fragment_of("C1")) == [
            "HO1",
            "O1",
        ]

    def test_linkage_combinations_shared_linking_atom(
        self,
        shared_linking_atom_def: ResidueDefinition,
    ):
        # Everything except those that combine posterior and crosslink
        assert set(shared_linking_atom_def._linkage_combinations) == {
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=False,
                leavers=frozenset(),
            ),
            _Linkages(
                prior=False,
                posterior=True,
                crosslink=False,
                leavers=frozenset({"HC3"}),
            ),
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=True,
                leavers=frozenset({"HC3"}),
            ),
            _Linkages(
                prior=True,
                posterior=False,
                crosslink=False,
                leavers=frozenset({"HN2"}),
            ),
            _Linkages(
                prior=True,
                posterior=True,
                crosslink=False,
                leavers=frozenset({"HN2", "HC3"}),
            ),
            _Linkages(
                prior=True,
                posterior=False,
                crosslink=True,
                leavers=frozenset({"HN2", "HC3"}),
            ),
        }

    def test_linkage_combinations_leaving_linking_atom(
        self,
        leaving_linking_atom_def: ResidueDefinition,
    ):
        # The posterior bond and crosslink can't both form because O1 leaves
        # with the crosslink; N1 has no leaving atoms so can't form a prior bond
        assert set(leaving_linking_atom_def._linkage_combinations) == {
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=False,
                leavers=frozenset(),
            ),
            _Linkages(
                prior=False,
                posterior=True,
                crosslink=False,
                leavers=frozenset({"HO1"}),
            ),
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=True,
                leavers=frozenset({"O1", "HO1"}),
            ),
        }

    def test_linkage_combinations_unassigned_leaving_atoms(self):
        resdef = ResidueDefinition.anon_from_smiles(
            "[C:1]([H:2])([H:3])([H:4])[O:5][H:6]",
            leaving_atoms=[6],
        )
        hydroxyl_hydrogen = unwrap(atom.name for atom in resdef.atoms if atom.leaving)

        assert set(resdef._linkage_combinations) == {
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=False,
                leavers=frozenset(),
            ),
            _Linkages(
                prior=False,
                posterior=False,
                crosslink=False,
                leavers=frozenset({hydroxyl_hydrogen}),
            ),
        }

    def test_to_graphs_shared_linking_atom(
        self,
        shared_linking_atom_def: ResidueDefinition,
    ):
        graphs = list(shared_linking_atom_def._to_graphs())

        assert {graph.attrs for graph in graphs} == set(
            shared_linking_atom_def._linkage_combinations,
        )
        for graph in graphs:
            c1 = unwrap(node for node in graph.nodes if node.name == "C1")
            assert len(list(graph.neighbours(c1))) == 4

            partners = {node.name for node in graph.nodes if node.symbol == ""}
            assert partners == {
                name
                for name, formed in [
                    ("C1_PRIOR", graph.attrs.prior),
                    ("N1_POSTERIOR", graph.attrs.posterior),
                    ("X_CROSSLINK", graph.attrs.crosslink),
                ]
                if formed
            }

    def test_to_graph_leaving_linking_atom(
        self,
        leaving_linking_atom_def: ResidueDefinition,
    ):
        posterior_only = unwrap(
            linkages
            for linkages in leaving_linking_atom_def._linkage_combinations
            if linkages.posterior
        )
        graph = leaving_linking_atom_def._to_graph(posterior_only)

        o1 = unwrap(node for node in graph.nodes if node.name == "O1")
        assert {node.name for node in graph.neighbours(o1)} == {"C1", "N1_POSTERIOR"}

    def test_to_graph_leaving_linking_atom_crosslink(
        self,
        leaving_linking_atom_def: ResidueDefinition,
    ):
        crosslink_only = unwrap(
            linkages
            for linkages in leaving_linking_atom_def._linkage_combinations
            if linkages.crosslink
        )
        graph = leaving_linking_atom_def._to_graph(crosslink_only)

        # The crosslink removes O1 and HO1, and its partner takes O1's place
        assert {"O1", "HO1"}.isdisjoint(node.name for node in graph.nodes)
        c1 = unwrap(node for node in graph.nodes if node.name == "C1")
        assert {node.name for node in graph.neighbours(c1)} == {
            "N1",
            "HC1",
            "HC2",
            "X_CROSSLINK",
        }

    @pytest.mark.parametrize(
        "resdef_fixture",
        ["leaving_linking_atom_def", "shared_linking_atom_def"],
    )
    def test_to_graph_nodes_are_present_atoms_or_wildcards(
        self,
        resdef_fixture: str,
        request: pytest.FixtureRequest,
    ):
        resdef: ResidueDefinition = request.getfixturevalue(resdef_fixture)
        for linkages in resdef._linkage_combinations:
            graph = resdef._to_graph(linkages)

            present = {node.name for node in graph.nodes if node.symbol != ""}
            assert present == {atom.name for atom in resdef.atoms} - linkages.leavers
            for node in graph.nodes:
                if node.symbol == "":
                    assert node.leaving
                else:
                    # Leaving atoms that stay in the residue are treated as core atoms
                    assert node == resdef.name_to_atom[node.name].replace(leaving=False)

    @pytest.mark.parametrize(
        "resdef_fixture",
        ["leaving_linking_atom_def", "shared_linking_atom_def"],
    )
    def test_to_graph_edges_carry_bond_definitions(
        self,
        resdef_fixture: str,
        request: pytest.FixtureRequest,
    ):
        resdef: ResidueDefinition = request.getfixturevalue(resdef_fixture)
        for linkages in resdef._linkage_combinations:
            graph = resdef._to_graph(linkages)
            node_idcs = {node.name: graph._node_idcs[node] for node in graph.nodes}

            expected: dict[tuple[str, str], BondDefinition] = {
                (bond.atom1, bond.atom2): bond
                for bond in resdef.bonds
                if bond.atom1 in node_idcs and bond.atom2 in node_idcs
            }
            # (linking atom, template bond, partner stand-in name)
            partner_bonds: list[tuple[str, BondDefinition, str]] = []
            if linkages.prior:
                assert resdef.linking_bond is not None
                partner_bonds.append(
                    (
                        resdef._prior_bond_linking_atom,
                        resdef.linking_bond,
                        resdef._prior_bond_partner_atom + "_PRIOR",
                    ),
                )
            if linkages.posterior:
                assert resdef.linking_bond is not None
                partner_bonds.append(
                    (
                        resdef._posterior_bond_linking_atom,
                        resdef.linking_bond,
                        resdef._posterior_bond_partner_atom + "_POSTERIOR",
                    ),
                )
            if linkages.crosslink:
                assert resdef.crosslink is not None
                partner_bonds.append(
                    (
                        resdef._crosslink_linking_atom,
                        resdef.crosslink,
                        resdef._crosslink_partner_atom + "_CROSSLINK",
                    ),
                )
            # Partner edges carry the template bond's order etc., renamed to
            # the atoms the edge actually joins
            for linking_atom, template, partner in partner_bonds:
                expected[linking_atom, partner] = template.replace(
                    atom1=linking_atom,
                    atom2=partner,
                )

            assert graph.n_edges == len(expected)
            # Every edge payload is distinct, so the graph's edge index agrees
            # with the underlying graph
            assert set(graph.edges) == set(expected.values())
            for (name_a, name_b), bond in expected.items():
                edge = graph._graph.get_edge_data(node_idcs[name_a], node_idcs[name_b])
                assert edge == bond

    def test_to_graph_absent_unassigned_leaving_atom_is_wildcard(self):
        resdef = ResidueDefinition.anon_from_smiles_marked_leaving("[H:1]C")
        leaving_h = unwrap(atom.name for atom in resdef.atoms if atom.leaving)
        carbon = unwrap(atom.name for atom in resdef.atoms if atom.symbol == "C")
        absent = unwrap(
            linkages for linkages in resdef._linkage_combinations if linkages.leavers
        )

        graph = resdef._to_graph(absent)

        wildcard = unwrap(node for node in graph.nodes if node.symbol == "")
        assert wildcard == AtomDefinition.with_defaults(leaving_h, "", leaving=True)
        assert [node.name for node in graph.neighbours(wildcard)] == [carbon]
        assert graph.n_nodes == len(resdef.atoms)

    def test_to_graph_absent_unassigned_fragment_keeps_only_attachment_atom(self):
        # O and H leave together; only O is bonded to the core, so only O gets
        # a wildcard and H is dropped from the graph
        resdef = ResidueDefinition.anon_from_smiles_marked_leaving("C[O:1][H:2]")
        oxygen = unwrap(atom.name for atom in resdef.atoms if atom.symbol == "O")
        hydroxyl_h = unwrap(
            atom.name for atom in resdef.atoms if atom.leaving and atom.symbol == "H"
        )
        carbon = unwrap(atom.name for atom in resdef.atoms if atom.symbol == "C")
        absent = unwrap(
            linkages for linkages in resdef._linkage_combinations if linkages.leavers
        )
        assert absent.leavers == {oxygen, hydroxyl_h}

        graph = resdef._to_graph(absent)

        wildcard = unwrap(node for node in graph.nodes if node.symbol == "")
        assert wildcard.name == oxygen
        assert hydroxyl_h not in {node.name for node in graph.nodes}
        assert [node.name for node in graph.neighbours(wildcard)] == [carbon]
        assert graph.n_nodes == len(resdef.atoms) - 1

    def test_to_graph_absent_unassigned_leaving_atom_bonded_to_two_core_atoms(self):
        # The epoxide oxygen leaves; its wildcard keeps both bonds to the ring
        resdef = ResidueDefinition.anon_from_smiles_marked_leaving("C1C[O:1]1")
        oxygen = unwrap(atom.name for atom in resdef.atoms if atom.leaving)
        carbons = {atom.name for atom in resdef.atoms if atom.symbol == "C"}
        absent = unwrap(
            linkages for linkages in resdef._linkage_combinations if linkages.leavers
        )

        graph = resdef._to_graph(absent)

        wildcard = unwrap(node for node in graph.nodes if node.symbol == "")
        assert wildcard.name == oxygen
        assert {node.name for node in graph.neighbours(wildcard)} == carbons
        node_idcs = {node.name: graph._node_idcs[node] for node in graph.nodes}
        for bond in resdef.bonds_to(oxygen):
            edge = graph._graph.get_edge_data(
                node_idcs[oxygen],
                node_idcs[bond.atom2],
            )
            assert edge in {bond, bond.flipped()}

    def test_validate_leaving_fragment_only_bonded_to_linking_atom(self):
        # X leaves when C forms its linking bond, but is also bonded to CA
        with pytest.raises(ResidueValidationError, match="non-leaving atoms"):
            ResidueDefinition.from_smiles(
                "[N:1]([H:5])([H:6])[C:2]1([H:7])[C:3]([H:8])([H:9])[C:4]1([H:10])[H:11]",
                atom_names={
                    1: "N",
                    2: "CA",
                    3: "C",
                    4: "X",
                    5: "H",
                    6: "H2",
                    7: "HA",
                    8: "HC1",
                    9: "HC2",
                    10: "HX1",
                    11: "HX2",
                },
                residue_name="DNG",
                linking_bond=PEPTIDE_BOND,
                leaving_atoms=[4, 6, 10, 11],
            )

    def test_validate_linking_atoms_have_single_leaving_fragment(
        self,
        tmp_ccd_cache: CcdCache,
    ):
        resdef = unwrap(
            resdef for resdef in tmp_ccd_cache["LYS"] if resdef.description == "LYSINE"
        )
        with pytest.raises(ResidueValidationError):
            resdef.replace(
                residue_name="LY6",
                crosslink=BondDefinition.with_defaults(atom1="NZ", atom2="CD"),
                atoms=[
                    (
                        atom.replace(leaving=True)
                        if atom.name in {"HZ2", "HZ3"}
                        else (
                            atom.replace(synonyms=(*atom.synonyms, "HZ"))
                            if atom.name == "HZ1"
                            else atom
                        )
                    )
                    for atom in resdef.atoms
                ],
                description=resdef.description + " w/ crosslink",
            )
