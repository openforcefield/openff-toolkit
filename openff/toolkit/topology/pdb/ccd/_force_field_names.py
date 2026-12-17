"""
Residue and atom naming conventions of common simulation force fields.

These tables translate Amber and CHARMM residue and atom names to those used by
the CCD. They are used by :py:meth:`CcdCache.with_amber_names
<openff.toolkit.topology.pdb.ccd.CcdCache.with_amber_names>` and
:py:meth:`CcdCache.with_charmm_names
<openff.toolkit.topology.pdb.ccd.CcdCache.with_charmm_names>`, and cover only
the residues shipped with the toolkit: the canonical amino acids, DNA and RNA
nucleotides, the ACE, NME and NH2 caps, water, and the monatomic ions
parametrized by Sage.

Sources:

- Amber: the ff14SB, OL15 and OL3 residue templates (as shipped in OpenMM's
  ``amber14`` directory) and AmberTools' ``atomic_ions.lib``.
- CHARMM: the CHARMM36 residue templates and patches (as shipped in OpenMM's
  ``charmm36.xml`` and ``charmm36/water.xml``) and GROMACS' ``charmm27.ff``
  building blocks and termini.
"""

from collections.abc import Mapping
from dataclasses import dataclass, field

from openff.toolkit.topology.pdb.exceptions import PabloError

from ..residue import ResidueDefinition

__all__: list[str] = []


@dataclass(frozen=True)
class _ResidueRenamer:
    """
    Some of the definitions of a CCD residue, under a force field's residue name.

    The alias is given every definition of ``ccd_name`` that has all of the
    ``present`` atoms, none of the ``absent`` atoms, and, if
    ``requires_crosslink`` is ``True``, can form a crosslink. This lets
    protonation-specific force field residue names like ``HID`` select only
    the matching protonation state of the CCD's ``HIS``.

    Selected definitions then have atoms renamed according to ``renames``
    (which may permute names) and gain the given ``synonyms``.
    """

    ccd_name: str
    """Name of the CCD residue to take definitions from"""
    present: frozenset[str] = frozenset()
    """Canonical atom names that the selected definitions must have"""
    absent: frozenset[str] = frozenset()
    """Canonical atom names that the selected definitions must lack"""
    requires_crosslink: bool = False
    """Whether the selected definitions must be able to form a crosslink"""
    renames: Mapping[str, str] = field(default_factory=dict[str, str])
    """Map from canonical CCD atom names to the force field's atom names"""
    synonyms: Mapping[str, tuple[str, ...]] = field(default_factory=dict[str, tuple[str, ...]])
    """Additional atom name synonyms, keyed by canonical name after renaming"""

    def selects(self, resdef: ResidueDefinition) -> bool:
        """Whether ``resdef`` is one of the definitions this alias refers to."""
        names = {atom.name for atom in resdef.atoms}
        return (
            self.present <= names
            and self.absent.isdisjoint(names)
            and (not self.requires_crosslink or resdef._can_form_crosslink)
        )

    def apply(self, resdef: ResidueDefinition, residue_name: str) -> ResidueDefinition:
        """Rename atoms, add synonyms, and set the residue name of ``resdef``."""
        renamed = _with_atoms_renamed(resdef, self.renames)
        return _with_synonyms_without_clashes(renamed, self.synonyms).replace(residue_name=residue_name)


def _with_atoms_renamed(resdef: ResidueDefinition, renames: Mapping[str, str]) -> ResidueDefinition:
    """
    Rename atoms of ``resdef`` simultaneously, so names may be swapped.

    Synonyms that become a canonical name are dropped. Linking and
    crosslinking atoms cannot be renamed, as bonds to neighbouring residues
    refer to them by name.
    """
    if not renames:
        return resdef

    linking_atoms = {
        name
        for bond in (resdef.linking_bond, resdef.crosslink)
        if bond is not None
        for name in (bond.atom1, bond.atom2)
    }
    if not linking_atoms.isdisjoint(renames):
        raise PabloError(f"Cannot rename linking atoms {sorted(linking_atoms & set(renames))}")

    new_names = {atom.name: renames.get(atom.name, atom.name) for atom in resdef.atoms}
    canonical_names = set(new_names.values())
    return resdef.replace(
        atoms=[
            atom.replace(
                name=new_names[atom.name],
                synonyms=[synonym for synonym in atom.synonyms if synonym not in canonical_names],
            )
            for atom in resdef.atoms
        ],
        bonds=[bond.replace(atom1=new_names[bond.atom1], atom2=new_names[bond.atom2]) for bond in resdef.bonds],
    )


def _with_synonyms_without_clashes(
    resdef: ResidueDefinition,
    synonyms: Mapping[str, tuple[str, ...]],
) -> ResidueDefinition:
    """
    Add synonyms to ``resdef``, skipping any that clash with a canonical name.

    A synonym that is also the canonical name of another atom in the same
    definition would make atom name lookup ambiguous, so it is dropped.
    """
    canonical_names = {atom.name for atom in resdef.atoms}
    return resdef.with_synonyms(
        {
            canonical: [synonym for synonym in names if synonym not in canonical_names]
            for canonical, names in synonyms.items()
        },
    )


# ---------------------------------------------------------------------------
# Amber
# ---------------------------------------------------------------------------

AMBER_RESIDUE_ALIASES: dict[str, tuple[_ResidueRenamer, ...]] = {
    # Histidine tautomers and protonation states
    "HID": (_ResidueRenamer("HIS", present=frozenset({"HD1"}), absent=frozenset({"HE2"})),),
    "HIE": (_ResidueRenamer("HIS", present=frozenset({"HE2"}), absent=frozenset({"HD1"})),),
    "HIP": (_ResidueRenamer("HIS", present=frozenset({"HD1", "HE2"})),),
    # Disulfide-bonded and deprotonated cysteine
    "CYX": (_ResidueRenamer("CYS", present=frozenset({"HG"}), requires_crosslink=True),),
    "CYM": (_ResidueRenamer("CYS", absent=frozenset({"HG"})),),
    # Protonated aspartate and glutamate
    "ASH": (_ResidueRenamer("ASP", present=frozenset({"HD2"})),),
    "GLH": (_ResidueRenamer("GLU", present=frozenset({"HE2"})),),
    # Neutral lysine: Amber removes HZ1, the CCD's deprotonated form removes HZ3
    "LYN": (_ResidueRenamer("LYS", absent=frozenset({"HZ3"}), synonyms={"HZ1": ("HZ3",)}),),
    # C-terminal amide cap
    "NHE": (_ResidueRenamer("NH2"),),
    # Nucleotides at the 5' end (5), 3' end (3), or both (N)
    **{
        f"{ccd_name}{suffix}": (_ResidueRenamer(ccd_name),)
        for ccd_name in ("DA", "DC", "DG", "DT", "A", "C", "G", "U")
        for suffix in ("5", "3", "N")
    },
    # Monatomic ions whose Amber names differ from the CCD's
    "NA+": (_ResidueRenamer("NA", synonyms={"NA": ("Na+", "NA+")}),),
    "K+": (_ResidueRenamer("K", synonyms={"K": ("K+",)}),),
    "CL-": (_ResidueRenamer("CL", synonyms={"CL": ("Cl-", "CL-")}),),
}
"""Map from Amber residue names to the CCD definitions they correspond to"""

AMBER_ATOM_NAME_SYNONYMS: dict[str, dict[str, tuple[str, ...]]] = {
    # N-terminal proline (NPRO) has H2 and H3; the CCD's has H and H2
    "PRO": {"H": ("H3",)},
}
"""Map from CCD residue name and canonical atom name to Amber synonyms"""


# ---------------------------------------------------------------------------
# CHARMM
# ---------------------------------------------------------------------------

_CHARMM_BACKBONE: dict[str, tuple[str, ...]] = {
    "H": ("HN", "HT1"),
    "H2": ("HT2",),
    "H3": ("HT3",),
    "O": ("OT1",),
    "OXT": ("OT2",),
}
_CHARMM_PRO_BACKBONE: dict[str, tuple[str, ...]] = {
    # N-terminal proline: PROP patch (HN1, HN2) or GROMACS (H1, H2)
    "H": ("HT1", "HN1", "H1"),
    "H2": ("HT2", "HN2"),
    "O": ("OT1",),
    "OXT": ("OT2",),
}
_CHARMM_NUCLEOTIDE: dict[str, tuple[str, ...]] = {
    "OP1": ("O1P",),
    "OP2": ("O2P",),
    "HO5'": ("H5T",),
    "HO3'": ("H3T",),
    # GROMACS
    "H5'": ("H5'1",),
    "H5''": ("H5'2",),
}
_CHARMM_DEOXYNUCLEOTIDE: dict[str, tuple[str, ...]] = {
    **_CHARMM_NUCLEOTIDE,
    # GROMACS
    "H2'": ("H2'1",),
    "H2''": ("H2'2",),
}
_CHARMM_RIBONUCLEOTIDE: dict[str, tuple[str, ...]] = {
    **_CHARMM_NUCLEOTIDE,
    # GROMACS: H2'2 is on C2' and H2'1 is on O2'
    "H2'": ("H2'2",),
    "HO2'": ("H2'1",),
}
_CHARMM_THYMINE_METHYL: dict[str, tuple[str, ...]] = {
    "C7": ("C5M",),
    "H71": ("H51",),
    "H72": ("H52",),
    "H73": ("H53",),
}

CHARMM_ATOM_NAME_SYNONYMS: dict[str, dict[str, tuple[str, ...]]] = {
    "ALA": _CHARMM_BACKBONE,
    "ARG": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",), "HD3": ("HD1",)},
    "ASN": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "ASP": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "CYS": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG": ("HG1",)},
    "GLN": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",)},
    "GLU": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",)},
    "GLY": {**_CHARMM_BACKBONE, "HA3": ("HA1",)},
    "HIS": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "ILE": {
        **_CHARMM_BACKBONE,
        "CD1": ("CD",),
        "HG13": ("HG11",),
        "HD11": ("HD1",),
        "HD12": ("HD2",),
        "HD13": ("HD3",),
    },
    "LEU": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "LYS": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",), "HD3": ("HD1",), "HE3": ("HE1",)},
    "MET": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",)},
    "PHE": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "PRO": {**_CHARMM_PRO_BACKBONE, "HB3": ("HB1",), "HG3": ("HG1",), "HD3": ("HD1",)},
    "SER": {**_CHARMM_BACKBONE, "HB3": ("HB1",), "HG": ("HG1",)},
    "THR": _CHARMM_BACKBONE,
    "TRP": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "TYR": {**_CHARMM_BACKBONE, "HB3": ("HB1",)},
    "VAL": _CHARMM_BACKBONE,
    # GROMACS names DNA residues like the CCD
    "DA": _CHARMM_DEOXYNUCLEOTIDE,
    "DC": _CHARMM_DEOXYNUCLEOTIDE,
    "DG": _CHARMM_DEOXYNUCLEOTIDE,
    "DT": {**_CHARMM_DEOXYNUCLEOTIDE, **_CHARMM_THYMINE_METHYL},
    # N-methylamide cap (CHARMM CT3)
    "NME": {"HN2": ("HN",)},
}
"""Map from CCD residue name and canonical atom name to CHARMM synonyms

Synonyms are only applied to definitions in which they do not clash with a
canonical atom name."""

# Native CHARMM uses one residue name for both RNA and DNA (made with the DEOX
# patch), and in RNA calls the C2' hydrogen H2'' and the O2' hydrogen H2'. The
# CCD calls these H2' and HO2', so RNA definitions need renaming, not synonyms.
_CHARMM_RNA_RENAMES: dict[str, str] = {"H2'": "H2''", "HO2'": "H2'"}

CHARMM_RESIDUE_ALIASES: dict[str, tuple[_ResidueRenamer, ...]] = {
    # Histidine tautomers and protonation states
    "HSD": (_ResidueRenamer("HIS", present=frozenset({"HD1"}), absent=frozenset({"HE2"})),),
    "HSE": (_ResidueRenamer("HIS", present=frozenset({"HE2"}), absent=frozenset({"HD1"})),),
    "HSP": (_ResidueRenamer("HIS", present=frozenset({"HD1", "HE2"})),),
    # Disulfide-bonded (GROMACS) and deprotonated cysteine
    "CYS2": (_ResidueRenamer("CYS", present=frozenset({"HG"}), requires_crosslink=True),),
    "CYM": (_ResidueRenamer("CYS", absent=frozenset({"HG"})),),
    # Protonated aspartate and glutamate, neutral lysine
    "ASPP": (_ResidueRenamer("ASP", present=frozenset({"HD2"})),),
    "GLUP": (_ResidueRenamer("GLU", present=frozenset({"HE2"})),),
    "LSN": (_ResidueRenamer("LYS", absent=frozenset({"HZ3"})),),
    # N-methylamide cap
    "CT3": (_ResidueRenamer("NME"),),
    # Nucleotides, native CHARMM: RNA or DNA under one name
    **{
        charmm_name: (
            _ResidueRenamer(rna_name, renames=_CHARMM_RNA_RENAMES, synonyms=_CHARMM_NUCLEOTIDE),
            _ResidueRenamer(f"D{rna_name}", synonyms=_CHARMM_NUCLEOTIDE),
        )
        for charmm_name, rna_name in (("ADE", "A"), ("CYT", "C"), ("GUA", "G"))
    },
    "URA": (_ResidueRenamer("U", renames=_CHARMM_RNA_RENAMES, synonyms=_CHARMM_NUCLEOTIDE),),
    "THY": (_ResidueRenamer("DT", synonyms={**_CHARMM_NUCLEOTIDE, **_CHARMM_THYMINE_METHYL}),),
    # Ribonucleotides, GROMACS
    **{
        f"R{rna_name}": (_ResidueRenamer(rna_name, synonyms=_CHARMM_RIBONUCLEOTIDE),)
        for rna_name in ("A", "C", "G", "U")
    },
    # Water
    "TIP3": (_ResidueRenamer("HOH", synonyms={"O": ("OH2",)}),),
    "SOL": (_ResidueRenamer("HOH", synonyms={"O": ("OW",), "H1": ("HW1",), "H2": ("HW2",)}),),
    # Monatomic ions
    "SOD": (_ResidueRenamer("NA", synonyms={"NA": ("SOD",)}),),
    "POT": (_ResidueRenamer("K", synonyms={"K": ("POT",)}),),
    "CLA": (_ResidueRenamer("CL", synonyms={"CL": ("CLA",)}),),
    "LIT": (_ResidueRenamer("LI", synonyms={"LI": ("LIT",)}),),
    "RUB": (_ResidueRenamer("RB", synonyms={"RB": ("RUB",)}),),
    "CES": (_ResidueRenamer("CS", synonyms={"CS": ("CES",)}),),
}
"""Map from CHARMM residue names to the CCD definitions they correspond to"""
