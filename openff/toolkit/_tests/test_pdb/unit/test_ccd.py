from tempfile import TemporaryDirectory

import pytest

from openff.toolkit.topology.pdb._utils import unwrap
from openff.toolkit.topology.pdb.ccd._ccdcache import CcdCache
from openff.toolkit.topology.pdb.residue import ResidueDefinition


@pytest.mark.parametrize(
    "resname",
    [
        "EST",
        "GDP",
    ],
)
def test_ccdcache_raises_by_default_with_internet(
    tmp_ccd_cache: CcdCache,
    resname: str,
):
    assert resname not in tmp_ccd_cache
    assert tmp_ccd_cache.auto_download is False
    with pytest.raises(KeyError):
        tmp_ccd_cache[resname]


@pytest.mark.parametrize(
    "resname",
    [
        "EST",
        "GDP",
    ],
)
def test_ccdcache_can_load_residues_with_internet(
    tmp_ccd_cache: CcdCache,
    resname: str,
):
    assert resname not in tmp_ccd_cache
    assert tmp_ccd_cache.auto_download is False

    tmp_ccd_cache.auto_download = True

    resdefs = tmp_ccd_cache[resname]
    assert len(resdefs) > 0


@pytest.mark.parametrize(
    "resname",
    [
        "EST",
        "GDP",
    ],
)
def test_ccdcache_can_manually_download_residues(tmp_ccd_cache: CcdCache, resname: str):
    assert resname not in tmp_ccd_cache

    resdefs = tmp_ccd_cache.get_from_ccd(resname)
    assert len(resdefs) > 0


@pytest.mark.disable_socket
@pytest.mark.parametrize(
    "resname",
    [
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "MET",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "TYR",
        "VAL",
        "DG",
        "DA",
        "DT",
        "DC",
        "G",
        "A",
        "U",
        "C",
        "ACE",
        "NME",
        "NA",
        "CL",
        "BR",
        "CS",
        "IOD",
        "LI",
        "RB",
        "XE",
        "F",
        "K",
        "HOH",
    ],
)
def test_ccdcache_can_load_common_residues_without_internet(
    tmp_ccd_cache: CcdCache,
    resname: str,
):
    tmp_ccd_cache[resname]


@pytest.mark.parametrize(
    ("resname", "expected_message"),
    [
        ("01", "unknown and absent from CCD"),
        ("UNK", "reserved residue name"),
        ("UNL", "reserved residue name"),
    ],
)
def test_ccdcache_gives_clear_errors(
    tmp_ccd_cache: CcdCache,
    resname: str,
    expected_message: str,
):
    tmp_ccd_cache.auto_download = True
    with pytest.raises(
        KeyError,
        match=expected_message,
        check=lambda e: e.args == (resname, expected_message),
    ):
        tmp_ccd_cache[resname]


def test_default_ccdcache_cys_definitions_unique(tmp_ccd_cache: CcdCache):
    cys_defs = tmp_ccd_cache["CYS"]
    assert len(set(cys_defs)) == len(cys_defs)


@pytest.mark.slow
def test_ccdcache_with(
    tmp_ccd_cache: CcdCache,
    hooh_def: ResidueDefinition,
    hoh_def: ResidueDefinition,
):
    assert "HOOH" not in tmp_ccd_cache
    new_ccdcache = tmp_ccd_cache.with_([hooh_def])
    assert new_ccdcache is not tmp_ccd_cache
    assert "HOOH" in new_ccdcache
    assert "HOOH" not in tmp_ccd_cache
    assert new_ccdcache["HOOH"] == (hooh_def,)

    assert "HOH" in tmp_ccd_cache
    assert tmp_ccd_cache["HOH"] != hoh_def
    new_ccdcache = tmp_ccd_cache.with_({"HOH": [hoh_def]})
    assert new_ccdcache is not tmp_ccd_cache
    assert new_ccdcache["HOH"] == (*tmp_ccd_cache["HOH"], hoh_def)


def test_ccdcache_with_replaced(tmp_ccd_cache: CcdCache, hoh_def: ResidueDefinition):
    assert "HOH" in tmp_ccd_cache
    assert tmp_ccd_cache["HOH"] != hoh_def
    new_ccdcache = tmp_ccd_cache.with_replaced({"HOH": [hoh_def]})
    assert new_ccdcache is not tmp_ccd_cache
    assert new_ccdcache["HOH"] == (hoh_def,)


@pytest.mark.slow
def test_ccdcache_without(tmp_ccd_cache: CcdCache, hooh_def: ResidueDefinition):
    assert "HOOH" not in tmp_ccd_cache
    ccdcache_with_hooh = tmp_ccd_cache.with_([hooh_def])
    new_ccdcache = ccdcache_with_hooh.without({"HOOH"})
    assert new_ccdcache is not ccdcache_with_hooh
    assert "HOOH" not in new_ccdcache
    assert "HOOH" in ccdcache_with_hooh


def test_with_patch():
    def test_patch(resdef: ResidueDefinition) -> list[ResidueDefinition]:
        return [
            resdef.replace(description=resdef.description + " test with_patch 1"),
            resdef.replace(description=resdef.description + " test with_patch 2"),
        ]

    with (
        TemporaryDirectory() as tmpdir0,
        TemporaryDirectory() as tmpdir1,
        TemporaryDirectory() as tmpdir2,
        TemporaryDirectory() as tmpdir3,
    ):
        cache0: CcdCache = CcdCache(
            library_paths=[],
            cache_path=tmpdir0,
            patches=[{"ACE": test_patch}],
            preload=["ACE"],
        )

        cache1: CcdCache = CcdCache(
            library_paths=[],
            cache_path=tmpdir1,
            patches=[{"ACE": test_patch}],
            auto_download=True,
        )

        cache2: CcdCache = CcdCache(
            library_paths=[],
            cache_path=tmpdir2,
            auto_download=True,
        ).with_patch("ACE", test_patch)

        cache3: CcdCache = CcdCache(
            library_paths=[],
            cache_path=tmpdir3,
            preload=["ACE"],
        ).with_patch("ACE", test_patch)

        correct_desc_seq = [
            "ACETYL GROUP test with_patch 1",
            "ACETYL GROUP test with_patch 2",
        ]
        assert [resdef.description for resdef in cache0["ACE"]] == correct_desc_seq, (
            "cache0 is out of order (patches arg with preload)"
        )
        assert [resdef.description for resdef in cache1["ACE"]] == correct_desc_seq, (
            "cache1 is out of order (patches arg without preload)"
        )
        assert [resdef.description for resdef in cache2["ACE"]] == correct_desc_seq, (
            "cache2 is out of order (with_patches method without preload)"
        )
        assert [resdef.description for resdef in cache3["ACE"]] == correct_desc_seq, (
            "cache3 is out of order (with_patches method with preload)"
        )

        assert cache0 == cache1
        assert cache1 == cache2
        assert cache2 == cache3
        assert cache0._patches == cache1._patches
        assert cache1._patches == cache2._patches
        assert cache2._patches == cache3._patches
        assert cache0._definitions == cache1._definitions
        assert cache1._definitions == cache2._definitions
        assert cache2._definitions == cache3._definitions
        assert cache0["ACE"] == cache1["ACE"]
        assert cache1["ACE"] == cache2["ACE"]
        assert cache2["ACE"] == cache3["ACE"]


def test_water(tmp_ccd_cache: CcdCache):
    hoh = unwrap(tmp_ccd_cache["HOH"])
    wat = unwrap(tmp_ccd_cache["WAT"])
    assert hoh.to_openff_molecule().is_isomorphic_with(wat.to_openff_molecule())
    assert hoh.virtual_sites == ()
    assert wat.virtual_sites == ()
    assert [atom.name for atom in hoh.atoms] == ["O", "H1", "H2"]
    assert [atom.name for atom in wat.atoms] == ["O", "H1", "H2"]

    ccd_with_sol = tmp_ccd_cache.with_([hoh.replace(residue_name="SOL")])

    sol = unwrap(resdef for resdef in ccd_with_sol["SOL"] if resdef.n_expected_atoms == 3)
    assert sol.virtual_sites == ()
    assert [atom.name for atom in sol.atoms] == ["O", "H1", "H2"]

    ccd_with_vsites = ccd_with_sol.with_vsite_water()

    hoh_vsites = ccd_with_vsites["HOH"]
    assert len(hoh_vsites) == 3
    assert hoh_vsites[0] == hoh
    assert hoh_vsites[1] == hoh.replace(virtual_sites=["EPW"])
    assert hoh_vsites[2] == hoh.replace(virtual_sites=["EP1", "EP2"])

    wat_vsites = ccd_with_vsites["WAT"]
    assert len(wat_vsites) == 3
    assert wat_vsites[0] == wat
    assert wat_vsites[1] == wat.replace(virtual_sites=["EPW"])
    assert wat_vsites[2] == wat.replace(virtual_sites=["EP1", "EP2"])

    sol_vsites = [resdef for resdef in ccd_with_vsites["SOL"] if len(resdef.atoms) == 3]
    assert len(sol_vsites) == 3
    assert sol_vsites[0] == sol
    assert sol_vsites[1] == sol.replace(virtual_sites=["EPW"])
    assert sol_vsites[2] == sol.replace(virtual_sites=["EP1", "EP2"])


@pytest.mark.disable_socket
def test_with_varied_protonation_gly_backbones(
    gly_def_neutral: ResidueDefinition,
    gly_def_zwitterionic: ResidueDefinition,
):
    with TemporaryDirectory() as tmpdir:
        ccd_cache = CcdCache(
            [],
            cache_path=tmpdir,
            extra_definitions={"GLY": [gly_def_neutral, gly_def_zwitterionic]},
        ).with_varied_protonation(
            "GLY",
            acidic=["HXT", "H3"],
            basic=[("N", "H3"), ("OXT", "HXT")],
        )

    # Variants from the neutral and zwitterionic definitions overlap (eg, the
    # neutral form protonated at N is the zwitterion protonated at OXT), so
    # there should be exactly one definition for each of the four backbone
    # protonation states. Which description survives depends on order, so
    # compare chemistry rather than descriptions.
    expected = [
        gly_def_neutral,
        gly_def_neutral.deprotonated_at("HXT"),
        gly_def_neutral.protonated_at("N", "H3"),
        gly_def_neutral.deprotonated_at("HXT").protonated_at("N", "H3"),
    ]
    assert len(ccd_cache["GLY"]) == len(expected)
    for expected_resdef in expected:
        assert sum(resdef._is_isomorphic_to(expected_resdef) for resdef in ccd_cache["GLY"]) == 1


def _canonical_names(resdef: ResidueDefinition) -> set[str]:
    return set(resdef.canonical_name_to_atom)


class TestWithAmberNames:
    def test_histidine_tautomers(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert all({"HD1"} <= _canonical_names(d) and "HE2" not in _canonical_names(d) for d in cache["HID"])
        assert all({"HE2"} <= _canonical_names(d) and "HD1" not in _canonical_names(d) for d in cache["HIE"])
        assert all({"HD1", "HE2"} <= _canonical_names(d) for d in cache["HIP"])

    def test_cyx_can_only_crosslink(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert len(cache["CYX"]) > 0
        assert all(resdef._can_form_crosslink for resdef in cache["CYX"])

    def test_cym_is_deprotonated(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert len(cache["CYM"]) > 0
        assert all("HG" not in _canonical_names(resdef) for resdef in cache["CYM"])

    def test_protonated_acids(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert all("HD2" in _canonical_names(resdef) for resdef in cache["ASH"])
        assert all("HE2" in _canonical_names(resdef) for resdef in cache["GLH"])

    def test_neutral_lysine_accepts_amber_hydrogen_names(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert len(cache["LYN"]) > 0
        # Amber names the remaining hydrogens HZ2 and HZ3, the CCD HZ1 and HZ2
        assert all({"HZ2", "HZ3"} <= set(resdef.name_to_atom) for resdef in cache["LYN"])

    def test_proline_accepts_h3(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names()

        assert any("H3" in resdef.name_to_atom for resdef in cache["PRO"])

    @pytest.mark.parametrize("res_name", ["NHE", "DA5", "DT3", "DCN", "A5", "U3", "GN"])
    def test_other_residues(self, tmp_ccd_cache: CcdCache, res_name: str):
        assert len(tmp_ccd_cache.with_amber_names()[res_name]) > 0

    @pytest.mark.parametrize(
        ("res_name", "atom_name"),
        [("NA+", "Na+"), ("NA+", "NA+"), ("K+", "K+"), ("CL-", "Cl-"), ("CL-", "CL-")],
    )
    def test_ions(self, tmp_ccd_cache: CcdCache, res_name: str, atom_name: str):
        cache = tmp_ccd_cache.with_amber_names()

        assert any(atom_name in resdef.name_to_atom for resdef in cache[res_name])


class TestWithCharmmNames:
    def test_histidine_tautomers(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_charmm_names()

        assert all({"HD1"} <= _canonical_names(d) and "HE2" not in _canonical_names(d) for d in cache["HSD"])
        assert all({"HE2"} <= _canonical_names(d) and "HD1" not in _canonical_names(d) for d in cache["HSE"])
        assert all({"HD1", "HE2"} <= _canonical_names(d) for d in cache["HSP"])

    def test_cys2_can_only_crosslink(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_charmm_names()

        assert len(cache["CYS2"]) > 0
        assert all(resdef._can_form_crosslink for resdef in cache["CYS2"])

    @pytest.mark.parametrize(
        ("res_name", "atom_name"),
        [
            ("ALA", "HN"),
            ("ALA", "HT1"),
            ("ALA", "OT2"),
            ("PRO", "HN1"),
            ("ILE", "CD"),
            ("GLY", "HA1"),
            ("SER", "HG1"),
            ("CYS", "HG1"),
            ("NME", "HN"),
            ("DA", "O1P"),
            ("DT", "C5M"),
            ("TIP3", "OH2"),
            ("SOL", "OW"),
            ("SOL", "HW1"),
            ("SOL", "HW2"),
            ("SOD", "SOD"),
            ("CLA", "CLA"),
            ("POT", "POT"),
        ],
    )
    def test_atom_name_synonyms(self, tmp_ccd_cache: CcdCache, res_name: str, atom_name: str):
        cache = tmp_ccd_cache.with_charmm_names()

        assert any(atom_name in resdef.name_to_atom for resdef in cache[res_name])

    @pytest.mark.parametrize("res_name", ["ASPP", "GLUP", "LSN", "CT3", "CYT", "GUA", "THY", "URA", "RA", "RU"])
    def test_other_residues(self, tmp_ccd_cache: CcdCache, res_name: str):
        assert len(tmp_ccd_cache.with_charmm_names()[res_name]) > 0

    def test_ribonucleotide_2_prime_hydrogens(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_charmm_names()

        ribo_adenines = [resdef for resdef in cache["ADE"] if "O2'" in resdef.canonical_name_to_atom]
        assert len(ribo_adenines) > 0
        for resdef in ribo_adenines:
            # CHARMM calls the hydroxyl hydrogen H2' and the carbon's hydrogen H2''
            assert set(resdef.atoms_bonded_to("O2'")) >= {"H2'"}
            assert set(resdef.atoms_bonded_to("C2'")) >= {"H2''"}


class TestForceFieldNamesCommon:
    @pytest.mark.parametrize("method", [CcdCache.with_amber_names, CcdCache.with_charmm_names])
    def test_does_not_mutate_original(self, tmp_ccd_cache: CcdCache, method):
        before = {res_name: tmp_ccd_cache[res_name] for res_name in tmp_ccd_cache}

        method(tmp_ccd_cache)

        assert {res_name: tmp_ccd_cache[res_name] for res_name in tmp_ccd_cache} == before

    def test_amber_names_compose_with_vsite_water(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_amber_names().with_vsite_water()

        assert len(cache["HID"]) > 0
        assert sorted(len(resdef.virtual_sites) for resdef in cache["HOH"]) == [0, 1, 2]

    def test_charmm_and_amber_names_compose(self, tmp_ccd_cache: CcdCache):
        cache = tmp_ccd_cache.with_charmm_names().with_amber_names()

        assert len(cache["HSD"]) > 0
        assert len(cache["HID"]) > 0
