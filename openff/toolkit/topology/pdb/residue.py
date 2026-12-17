"""
Classes for defining custom residues.
"""

import dataclasses
import itertools
import logging
from collections import defaultdict
from collections.abc import Collection, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from copy import deepcopy
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import TYPE_CHECKING, Literal, Self, TextIO

from openff.units import elements, unit
from rdkit.Chem import MolToSmarts

from openff.toolkit.topology import Molecule
from openff.toolkit.topology.pdb._graph import Graph
from openff.toolkit.topology.pdb._rdkit import ORDER_TO_BOND_TYPE, PERIODIC_TABLE, RdSmarts
from openff.toolkit.topology.pdb._utils import (
    __UNSET__,
    draw_molecule,
    flatten,
    react,
    sort_tuple,
    unwrap,
)
from openff.toolkit.topology.pdb.exceptions import (
    PabloError,
    ResidueAtomSmartsInvalidError,
    ResidueBondSmartsInvalidError,
    ResidueValidationError,
)
from openff.toolkit.utils import RDKitToolkitWrapper

if TYPE_CHECKING:
    import IPython.core.display

logger = logging.getLogger(__name__)

__all__ = [
    "AtomDefinition",
    "BondDefinition",
    "ResidueDefinition",
]

_residue_definition_skip_validation = False


@contextmanager
def _skip_residue_definition_validation():
    global _residue_definition_skip_validation
    _residue_definition_skip_validation = True
    try:
        yield
    finally:
        _residue_definition_skip_validation = False


@dataclass(frozen=True)
class AtomDefinition:
    """
    Description of an atom in a residue from the Chemical Component Dictionary (CCD).
    """

    name: str
    """The canonical name of this atom"""
    synonyms: tuple[str, ...]
    """Other names this atom can have"""
    symbol: str
    """The elemental symbol for this atom"""
    leaving: bool
    """
    Whether this atom is absent when a bond is formed between two residues.

    When a bond is formed between this residue and another, a "leaving fragment"
    must be removed to satisfy the valence model with the new bond. The leaving
    fragment is computed by identifying a single leaving atom bonded to each of
    the atoms forming the bond, as well as all leaving atoms bonded to those
    first leaving atoms.

    See also
    --------
    openff.toolkit.topology.pdb.ResidueDefinition.linking_bond,
    openff.toolkit.topology.pdb.ResidueDefinition.crosslink
    """
    charge: int
    """The formal charge of this atom"""
    aromatic: bool
    """Whether this atom is aromatic"""
    stereo: Literal["S", "R"] | None
    """The chirality of this atom"""

    @classmethod
    def with_defaults(
        cls,
        name: str,
        symbol: str,
        *,
        synonyms: Iterable[str] = (),
        leaving: bool = False,
        charge: int = 0,
        aromatic: bool = False,
        stereo: Literal["S", "R"] | None = None,
    ) -> Self:
        """
        Construct a new atom definition, optionally using some default values.
        """
        return cls(
            name=name,
            symbol=symbol,
            synonyms=tuple(synonyms),
            leaving=leaving,
            charge=charge,
            aromatic=aromatic,
            stereo=stereo,
        )

    def replace(
        self,
        *,
        name: str | __UNSET__ = __UNSET__(),
        symbol: str | __UNSET__ = __UNSET__(),
        synonyms: Iterable[str] | __UNSET__ = __UNSET__(),
        leaving: bool | __UNSET__ = __UNSET__(),
        charge: int | __UNSET__ = __UNSET__(),
        aromatic: bool | __UNSET__ = __UNSET__(),
        stereo: Literal["S", "R"] | None | __UNSET__ = __UNSET__(),  # noqa: RUF036 -- unset sentinel should go last
    ) -> Self:
        """Return a copy of ``self`` with the specified attributes replaced."""
        return self.__class__(
            name=self.name if isinstance(name, __UNSET__) else name,
            symbol=self.symbol if isinstance(symbol, __UNSET__) else symbol,
            synonyms=(self.synonyms if isinstance(synonyms, __UNSET__) else tuple(synonyms)),
            leaving=self.leaving if isinstance(leaving, __UNSET__) else leaving,
            charge=self.charge if isinstance(charge, __UNSET__) else charge,
            aromatic=self.aromatic if isinstance(aromatic, __UNSET__) else aromatic,
            stereo=self.stereo if isinstance(stereo, __UNSET__) else stereo,
        )

    def __repr__(self) -> str:
        return (
            f"AtomDefinition(name={self.name!r}"
            + (f", synonyms={self.synonyms!r}" if self.synonyms else "")
            + (
                f", symbol={self.symbol!r}"
                if (self.symbol == "" or not self.name.upper().startswith(self.symbol.upper()))
                else ""
            )
            + ", ...)"
        )

    @property
    def names(self) -> set[str]:
        """The set of the canonical name and all synonyms"""
        return {self.name, *self.synonyms}


@dataclass(frozen=True)
class BondDefinition:
    """
    Description of a bond in a residue from the Chemical Component Dictionary (CCD).
    """

    atom1: str
    """The canonical name of the first atom in this bond"""
    atom2: str
    """The canonical name of the second atom in this bond"""
    order: int
    """The bond order of this bond (1 for single bond, 2 for double bond, etc.)"""
    aromatic: bool
    """``True`` if this bond is aromatic, ``False`` otherwise"""
    stereo: Literal["E", "Z"] | None
    """The stereochemistry of this bond."""

    def flipped(self) -> Self:
        """The same bond, but with the atoms in the opposite order"""
        return dataclasses.replace(self, atom1=self.atom2, atom2=self.atom1)

    @classmethod
    def with_defaults(
        cls,
        atom1: str,
        atom2: str,
        *,
        order: int = 1,
        aromatic: bool = False,
        stereo: Literal["E", "Z"] | None = None,
    ) -> Self:
        """
        Construct a new bond definition, optionally using some default values.
        """
        return cls(
            atom1=atom1,
            atom2=atom2,
            order=order,
            aromatic=aromatic,
            stereo=stereo,
        )

    def replace(
        self,
        *,
        atom1: str | __UNSET__ = __UNSET__(),
        atom2: str | __UNSET__ = __UNSET__(),
        order: int | __UNSET__ = __UNSET__(),
        aromatic: bool | __UNSET__ = __UNSET__(),
        stereo: Literal["E", "Z"] | None | __UNSET__ = __UNSET__(),  # noqa: RUF036 -- unset sentinel should go last
    ) -> Self:
        """Return a copy of ``self`` with the specified attributes replaced."""
        return self.__class__(
            atom1=self.atom1 if isinstance(atom1, __UNSET__) else atom1,
            atom2=self.atom2 if isinstance(atom2, __UNSET__) else atom2,
            order=self.order if isinstance(order, __UNSET__) else order,
            aromatic=(self.aromatic if isinstance(aromatic, __UNSET__) else aromatic),
            stereo=self.stereo if isinstance(stereo, __UNSET__) else stereo,
        )


@dataclass(frozen=True)
class _Linkages:
    """
    A combination of external bonds formed by a residue.

    See :py:attr:`ResidueDefinition._linkage_combinations`.
    """

    prior: bool
    """Whether the residue bonds to the previous residue in its polymer"""
    posterior: bool
    """Whether the residue bonds to the next residue in its polymer"""
    crosslink: bool
    """Whether the residue forms its crosslink"""
    leavers: frozenset[str]
    """Canonical names of the leaving atoms absent under this combination"""

    def report(self) -> str:
        """
        Three characters showing the prior bond, crosslink and posterior bond.

        Each is ``"←"``, ``"×"`` and ``"→"`` respectively if the bond is formed
        and ``"·"`` if not.
        """
        return ("←" if self.prior else "·") + ("×" if self.crosslink else "·") + ("→" if self.posterior else "·")


type ResidueGraph = Graph[AtomDefinition, BondDefinition, _Linkages]
"""A residue definition's atoms and bonds under one combination of linkages"""


@dataclass(frozen=True)
class ResidueDefinition:
    """
    Description of a residue from the Chemical Component Dictionary (CCD).
    """

    residue_name: str | None
    """
    The 3- or 4-letter residue code used in PDB files, or ``None`` if only used anonymously.
    """
    description: str
    """A longer description of the residue"""
    linking_bond: BondDefinition | None
    """Description of how this residue may bond to its neighbours in a polymer

    If the residue is only found as a monomer, ``None``. Otherwise, a
    ``BondDefinition``. The ``atom1`` and ``atom2`` attributes give the
    canonical atom names of the atoms that form the linking bond. ``atom1`` is
    the name of the atom in the residue preceding the bond, and ``atom2`` is in
    the residue after the bond. Any atoms that the bond between residues
    replaces should be marked as ``atom.leaving=True``; there must be either
    zero or one leaving fragments for each atom in a linking bond for the
    residue definition to validate, and there must be exactly one for a bond to
    form.

    A linking bond will be formed to join two residues if and only if all of the
    below are true:

    - The residues' atom records are sequential in the PDB file, or a CONECT
      record exists defining the polymer bond
    - The residues have the same chain ID
    - There is no TER record between the residues in the PDB file
    - The two residues have identical ``linking_bond`` attributes
    - All leaving atoms associated with ``linking_bond.atom1`` are absent in
      the first encountered residue, and all leaving atoms associated with
      ``linking_bond.atom2`` are absent in the latter residue. Leaving atoms
      are those that have the ``AtomDefinition.leaving`` attribute set to
      ``True``. A leaving atom is associated with atom `a` if it is bonded to
      `a`, or it is bonded to a leaving atom associated with `a`.
    - There is at least one leaving atom associated with each linking atom

    The charge of linking atoms is not modified; any change in valence is
    accounted for via the removal of leaving atoms.
    """
    crosslink: BondDefinition | None
    """Optional description of a crosslink between this residue and another.

    A crosslink is a bond between this residue and another. Crosslinks differ
    from linking bonds primarily because they may occur between residues that
    are do not appear sequentially in the PDB file. Crosslinks cannot occur
    within a residue; use a bond or residue variant instead.

    If the residue does not form cross links, ``None``. Otherwise, a
    ``BondDefinition``. The ``atom1`` and ``atom2`` attributes give the canonical
    atom names of the atoms that form the crosslink. ``atom1`` is the name of
    the atom in this residue, and ``atom2`` is in the other residue. Any atoms
    that the bond between residues replaces should be marked as
    ``atom.leaving=True``; there must be either zero or one leaving fragments
    for each atom in a linking bond for the residue definition to validate, and
    there must be exactly one for a bond to form.

    A crosslink will be formed between two residues if and only if all of the
    below are true:

    - The two residues' ``crosslink`` attributes are identical except that their
      atom names are reversed
    - All leaving atoms associated with each residues' ``crosslink.atom1``
      attribute are absent in that residue. Leaving atoms are those that have
      the ``AtomDefinition.leaving`` attribute set to ``True``. A leaving atom
      is associated with atom `a` if it is bonded to `a`, or it is bonded to a
      leaving atom associated with `a`.
    - There is at least one leaving atom associated with each cross-linking atom

    The charge of linking atoms is not modified; any change in valence is
    accounted for via the removal of leaving atoms.
    """
    atoms: tuple[AtomDefinition, ...]
    """The atom definitions that make up this residue.

    Atoms may be marked as `leaving` only if they are associated with a
    linking or crosslinking bond; see the API documentation for those fields.
    All atoms must have unique canonical names."""
    bonds: tuple[BondDefinition, ...]
    """The bond definitions that make up this residue"""
    virtual_sites: tuple[str, ...]
    """Atom names that represent virtual sites.

    All these names must be present for the residue definition to match."""

    @property
    def n_expected_atoms(self) -> int:
        """The number of atoms that a matching residue without any linkages has.

        In practice, the number of atoms including leaving atoms, plus the
        number of virtual sites. A residue with linkages can have no more than
        this many atoms.
        """
        return len(self.atoms) + len(self.virtual_sites)

    @property
    def n_core_atoms(self) -> int:
        """The number of non-leaving atoms in the residue.

        Excludes virtual sites. A matching residue can have no fewer than this
        many atoms.
        """
        return sum(1 for atom in self.atoms if not atom.leaving)

    def __repr__(self) -> str:
        return f"ResidueDefinition(description={self.description!r}, ...)"

    def replace(
        self,
        *,
        residue_name: str | __UNSET__ = __UNSET__(),
        description: str | __UNSET__ = __UNSET__(),
        linking_bond: BondDefinition | None | __UNSET__ = __UNSET__(),  # noqa: RUF036 -- unset sentinel should go last
        crosslink: BondDefinition | None | __UNSET__ = __UNSET__(),  # noqa: RUF036 -- unset sentinel should go last
        atoms: Iterable[AtomDefinition] | __UNSET__ = __UNSET__(),
        bonds: Iterable[BondDefinition] | __UNSET__ = __UNSET__(),
        virtual_sites: Iterable[str] | __UNSET__ = __UNSET__(),
    ) -> Self:
        """Return a copy of ``self`` with the specified attributes replaced."""
        return self.__class__(
            residue_name=(self.residue_name if isinstance(residue_name, __UNSET__) else residue_name),
            description=(self.description if isinstance(description, __UNSET__) else description),
            linking_bond=(self.linking_bond if isinstance(linking_bond, __UNSET__) else linking_bond),
            crosslink=self.crosslink if isinstance(crosslink, __UNSET__) else crosslink,
            atoms=self.atoms if isinstance(atoms, __UNSET__) else tuple(atoms),
            bonds=self.bonds if isinstance(bonds, __UNSET__) else tuple(bonds),
            virtual_sites=(self.virtual_sites if isinstance(virtual_sites, __UNSET__) else tuple(virtual_sites)),
        )

    @property
    def is_anonymous(self) -> bool:
        """
        ``True`` if atom names may be used for matching, ``False`` otherwise.
        """
        return self.residue_name is None

    def __post_init__(self):
        if _residue_definition_skip_validation:
            return

        self._validate()

    def _validate(self):
        if (
            self.linking_bond is None
            and self.crosslink is None
            and True in {atom.leaving for atom in self.atoms}
            and not self.is_anonymous
        ):
            raise ResidueValidationError(
                f"{self.residue_name}: Leaving atoms were specified, but there is no linking bond or crosslink",
            )
        if len({atom.name for atom in self.atoms}) != len(self.atoms):
            raise ResidueValidationError(
                f"{self.residue_name}: All atoms must have unique canonical names",
            )

        unassigned_leaving_atoms = self._unassigned_leaving_atoms()
        if len(unassigned_leaving_atoms) != 0 and not self.is_anonymous:
            raise ResidueValidationError(
                f"{self.residue_name}: Leaving atoms could not be assigned to a"
                + f" bond: {unassigned_leaving_atoms}",
            )

        all_canonical_names = {atom.name for atom in self.atoms}
        all_synonyms = set(flatten(atom.synonyms for atom in self.atoms))
        all_atom_names = all_canonical_names.union(all_synonyms)
        if not set(self.virtual_sites).isdisjoint(all_atom_names):
            raise ResidueValidationError(
                f"{self.residue_name}: Virtual sites may not clash with any atom name"
                + f" or synonym: {all_atom_names.intersection(self.virtual_sites)}",
            )

        linking_atoms: list[tuple[str, int]] = []
        if self.linking_bond is not None:
            linking_atoms.extend(
                [
                    (self.linking_bond.atom1, self.linking_bond.order),
                    (self.linking_bond.atom2, self.linking_bond.order),
                ],
            )
        if self.crosslink is not None:
            linking_atoms.append((self.crosslink.atom1, self.crosslink.order))
        for linking_atom, bond_order in linking_atoms:
            bonded_atoms = [atom for atom in self.atoms_bonded_to(linking_atom) if self.name_to_atom[atom].leaving]
            if len(bonded_atoms) > 1:
                raise ResidueValidationError(
                    f"{self.residue_name} ({self.description}): Linking atom"
                    + f" {linking_atom} must be bonded to no more than 1 leaving atom",
                )
            elif len(bonded_atoms) == 0:
                continue

            # Removing any leaving fragment must not break any bond other than
            # the one to the linking atom
            dangling_bonds = sorted(
                (leaving_atom, core_atom)
                for leaving_atom in self._leaving_fragment_of(linking_atom)
                for core_atom in self.atoms_bonded_to(leaving_atom)
                if core_atom != linking_atom and not self.name_to_atom[core_atom].leaving
            )
            if dangling_bonds:
                raise ResidueValidationError(
                    f"{self.residue_name} ({self.description}): Leaving fragment"
                    + f" of linking atom {linking_atom} is bonded to non-leaving"
                    + f" atoms other than the linking atom: {dangling_bonds}",
                )

            bonded_atom = unwrap(bonded_atoms)
            replaced_bond_order = unwrap(
                bond.order
                for bond in self.bonds
                if (sort_tuple((bond.atom1, bond.atom2)) == sort_tuple((linking_atom, bonded_atom)))
            )
            if bond_order != replaced_bond_order:
                raise ResidueValidationError(
                    f"{self.residue_name} ({self.description}): Bond between"
                    + f" linking atom {linking_atom} and leaving fragment"
                    + f" beginning at atom {bonded_atom} has order"
                    + f" {replaced_bond_order}, but the linking bond has order"
                    + f" {bond_order}",
                )

    @classmethod
    def anon_from_molecule(
        cls,
        molecule: Molecule,
        description: str | None = None,
        virtual_sites: Collection[str] = (),
    ) -> Self:
        """
        Create an anoymous ``ResidueDefinition`` from an ``openff.toolkit.Molecule``.

        Parameters
        ----------
        molecule
            The ``Molecule`` object. Leaving atoms are identified from the atom
            metadata; atom's whose metadata includes a truthy value for the key
            ``"leaving_atom"`` are marked as leaving atoms.
        description
            An optional string describing the residue. Taken from ``molecule``
            ``"description"`` property if ``None``. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        """
        molecule_crosslink = molecule.properties.get("crosslink")
        if isinstance(molecule_crosslink, BondDefinition):
            crosslink = molecule_crosslink
        else:
            crosslink = None

        molecule_linking_bond = molecule.properties.get("linking_bond")
        if isinstance(molecule_linking_bond, BondDefinition):
            linking_bond = molecule_linking_bond
        else:
            linking_bond = None

        if description is None:
            molecule_description = molecule.properties.get("description")
            if isinstance(molecule_description, str):
                description = molecule_description
            else:
                description = ""

        # Atoms are named by index, except those named in the linking bond or
        # crosslink, which must keep their names so those bonds can find them
        linking_atom_names: set[str] = set()
        if linking_bond is not None:
            linking_atom_names.update([linking_bond.atom1, linking_bond.atom2])
        if crosslink is not None:
            linking_atom_names.add(crosslink.atom1)

        # Support the old `substructure_atom` way of specifying leaving atoms
        # when it's specified for all atoms and not contradicted by `leaving_atom`
        if all(atom.metadata.get("substructure_atom") in (True, False) for atom in molecule.atoms) and all(
            atom.metadata["substructure_atom"] == (not atom.metadata["leaving_atom"])
            for atom in molecule.atoms
            if "leaving_atom" in atom.metadata
        ):
            use_substructure_atom_metadata = True
        else:
            use_substructure_atom_metadata = False

        extra_index = molecule.n_atoms
        used_linking_atom_names: set[str] = set()
        atoms: list[AtomDefinition] = []
        for index, atom in enumerate(molecule.atoms):
            # Anonymise the non-linking names. If the index would clash,
            # choose a non-clashing name from past the end of the molecule. If
            # there is a duplicate linking atom name, raise.
            if atom.name in used_linking_atom_names:
                raise ResidueValidationError(
                    f"Multiple atoms with linking atom name {atom.name!r}: must be unique",
                )
            elif atom.name in linking_atom_names:
                name = atom.name
                used_linking_atom_names.add(name)
            else:
                while str(index) in linking_atom_names:
                    index = extra_index
                    extra_index += 1
                name = str(index)

            atoms.append(
                AtomDefinition(
                    name=name,
                    synonyms=(),
                    symbol=atom.symbol,
                    leaving=(
                        not bool(atom.metadata.get("substructure_atom"))
                        if use_substructure_atom_metadata
                        else bool(atom.metadata.get("leaving_atom"))
                    ),
                    charge=atom.formal_charge.m_as(unit.elementary_charge),  # type: ignore[arg-type] # pyright: ignore[reportArgumentType]
                    stereo=atom.stereochemistry,
                    aromatic=atom.is_aromatic,
                ),
            )

        bonds: list[BondDefinition] = []
        for bond in molecule.bonds:
            bonds.append(
                BondDefinition(
                    atom1=atoms[bond.atom1.molecule_atom_index].name,
                    atom2=atoms[bond.atom2.molecule_atom_index].name,
                    order=bond.bond_order,
                    aromatic=bond.is_aromatic,
                    stereo=bond.stereochemistry,
                ),
            )

        return cls(
            residue_name=None,
            description=description,
            linking_bond=linking_bond,
            crosslink=crosslink,
            atoms=tuple(atoms),
            bonds=tuple(bonds),
            virtual_sites=tuple(virtual_sites),
        )

    @classmethod
    def from_molecule(
        cls,
        molecule: Molecule,
        residue_name: str | None = None,
        description: str | None = None,
        linking_bond: BondDefinition | None = None,
        crosslink: BondDefinition | None = None,
        virtual_sites: Collection[str] = (),
    ) -> Self:
        """
        Create a ``ResidueDefinition`` from an ``openff.toolkit.Molecule``.

        Parameters
        ----------
        molecule
            The ``Molecule`` object. Canonical names are taken from the atom
            names in this object. Leaving atoms are identified from the atom
            metadata; atom's whose metadata includes a truthy value for the key
            ``"leaving_atom"`` are marked as leaving atoms. Synonyms are never
            set.
        residue_name
            The 3-letter code used to identify the residue in a PDB file. If
            ``None``, takes name from atom's ``"residue_name"`` metadata entry,
            or raises ``ValueError`` if they do not all agree. See also
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.residue_name`
        linking_bond
            Residue linking bond. May be taken from ``molecule``
            ``"linking_bond"`` property if ``None``. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.linking_bond`
        crosslink
            Residue crosslink. May be taken from ``molecule`` ``"crosslink"``
            property if ``None``. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.crosslink`
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        description
            An optional string describing the residue. Taken from ``molecule``
            ``"description"`` property if ``None``. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        """
        if residue_name is None:
            atom_residue_names = {atom.metadata.get("residue_name", None) for atom in molecule.atoms}
            if len(atom_residue_names) == 1:
                atom_residue_name = unwrap(atom_residue_names)
                if isinstance(atom_residue_name, str):
                    residue_name = atom_residue_name
                else:
                    raise PabloError("could not infer residue name from atom metadata")
            else:
                raise PabloError("could not infer residue name from atom metadata")

        if crosslink is None:
            molecule_crosslink = molecule.properties.get("crosslink")
            if isinstance(molecule_crosslink, BondDefinition):
                crosslink = molecule_crosslink

        if linking_bond is None:
            molecule_linking_bond = molecule.properties.get("linking_bond")
            if isinstance(molecule_linking_bond, BondDefinition):
                linking_bond = molecule_linking_bond

        if description is None:
            molecule_description = molecule.properties.get("description")
            if isinstance(molecule_description, str):
                description = molecule_description
            else:
                description = ""

        # Support the old `substructure_atom` way of specifying leaving atoms
        # when it's specified for all atoms and not contradicted by `leaving_atom`
        if all(atom.metadata.get("substructure_atom") in (True, False) for atom in molecule.atoms) and all(
            atom.metadata["substructure_atom"] == (not atom.metadata["leaving_atom"])
            for atom in molecule.atoms
            if "leaving_atom" in atom.metadata
        ):
            use_substructure_atom_metadata = True
        else:
            use_substructure_atom_metadata = False

        atoms: list[AtomDefinition] = []
        for atom in molecule.atoms:
            synonyms_str = str(atom.metadata.get("synonyms", ""))
            atoms.append(
                AtomDefinition(
                    name=atom.name,
                    synonyms=tuple(synonyms_str.split()),
                    symbol=atom.symbol,
                    leaving=(
                        not bool(atom.metadata.get("substructure_atom"))
                        if use_substructure_atom_metadata
                        else bool(atom.metadata.get("leaving_atom"))
                    ),
                    charge=atom.formal_charge.m_as(unit.elementary_charge),  # type: ignore[arg-type] # pyright: ignore[reportArgumentType]
                    stereo=atom.stereochemistry,
                    aromatic=atom.is_aromatic,
                ),
            )
        bonds: list[BondDefinition] = []
        for bond in molecule.bonds:
            bonds.append(
                BondDefinition(
                    atom1=bond.atom1.name,
                    atom2=bond.atom2.name,
                    order=bond.bond_order,
                    aromatic=bond.is_aromatic,
                    stereo=bond.stereochemistry,
                ),
            )

        return cls(
            residue_name=residue_name,
            description=description,
            linking_bond=linking_bond,
            crosslink=crosslink,
            atoms=tuple(atoms),
            bonds=tuple(bonds),
            virtual_sites=tuple(virtual_sites),
        )

    @classmethod
    def from_capped_molecule(
        cls,
        molecule: Molecule,
        residue_name: str,
        leaving_atom_indices: Collection[int],
        linking_bond: BondDefinition,
        crosslink: BondDefinition | None = None,
        virtual_sites: Collection[str] = (),
        description: str | None = None,
    ) -> Self:
        """
        Create a linking ``ResidueDefinition`` from an ``openff.toolkit.Molecule``

        Parameters
        ----------
        residue_name
            The 3-letter code used to identify the residue in a PDB file. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.residue_name`
        molecule
            The ``Molecule`` object. Canonical names are taken from the atom
            names in this object. Synonyms are never set.
        leaving_atom_indices
            Indices of atoms within the ``molecule`` argument that should be
            marked as leaving atoms. See
            :py:data:`openff.toolkit.topology.pdb.residue.AtomDefinition.leaving`
        linking_bond
            The bond linking this residue to its neighbours in a polymer. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.linking_bond`
        crosslink
            See :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.crosslink`
        description
            An optional string describing the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        """
        molecule = deepcopy(molecule)
        for i in leaving_atom_indices:
            molecule.atom(i).metadata["leaving_atom"] = True
        return cls.from_molecule(
            residue_name=residue_name,
            molecule=molecule,
            linking_bond=linking_bond,
            crosslink=crosslink,
            description=description,
            virtual_sites=virtual_sites,
        )

    @classmethod
    def anon_from_sdf(
        cls,
        file: str | Path | TextIO,
        description: str | None = None,
    ) -> Self:
        """
        Create an anonymous residue definition from an SDF file of a single molecule
        """
        mol = Molecule.from_file(
            file,
            file_format="SDF",
            toolkit_registry=RDKitToolkitWrapper(),
        )
        if not isinstance(mol, Molecule):
            mol = unwrap(mol)
        if description is None:
            description = str(file)
            if len(description) > 30:
                description = description[:3] + "..." + description[-23:]
        return cls.anon_from_molecule(mol, description=description)

    @classmethod
    def anon_from_smiles(
        cls,
        smiles: str,
        leaving_atoms: Collection[int] = (),
        virtual_sites: Collection[str] = (),
        description: str | None = None,
    ) -> Self:
        """
        Create an anonymous ``ResidueDefinition`` from a SMILES string.

        Parameters
        ----------
        smiles
            The SMILES string.
        leaving_atoms
            SMILES string mapping numbers for atoms that should be marked as
            leaving atoms.
        description
            An optional string describing the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        """
        molecule = Molecule.from_smiles(
            smiles,
            allow_undefined_stereo=True,
        )
        leaving_atom_indices = {i - 1 for i in leaving_atoms}

        for i, atom in enumerate(molecule.atoms):
            if i in leaving_atom_indices:
                atom.metadata["leaving_atom"] = True

        return cls.anon_from_molecule(
            molecule=molecule,
            description=smiles if description is None else description,
            virtual_sites=virtual_sites,
        )

    @classmethod
    def anon_from_smiles_marked_leaving(
        cls,
        smiles: str,
        *,
        virtual_sites: Collection[str] = (),
        description: str | None = None,
    ) -> Self:
        """
        Create an anonymous ``ResidueDefinition`` from a partially mapped SMILES.

        The mapped atoms are treated as leaving atoms.

        Parameters
        ----------
        smiles
            The SMILES string. Leaving atoms should be mapped. All other atoms
            must not be.
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        description
            An optional string describing the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        """
        molecule = Molecule.from_smiles(
            smiles,
            allow_undefined_stereo=True,
        )

        neighbours: defaultdict[int, set[int]] = defaultdict(set)
        for atom1, atom2 in molecule.nth_degree_neighbors(1):
            neighbours[atom1.molecule_atom_index].add(atom2.molecule_atom_index)
            neighbours[atom2.molecule_atom_index].add(atom1.molecule_atom_index)

        for i in molecule.properties["atom_map"]:
            atom = molecule.atom(i)
            atom.metadata["leaving_atom"] = True

        return cls.anon_from_molecule(
            molecule=molecule,
            description=smiles if description is None else description,
            virtual_sites=virtual_sites,
        )

    @classmethod
    def anon_from_smiles_marked_nonleaving(
        cls,
        smiles: str,
        *,
        virtual_sites: Collection[str] = (),
        description: str | None = None,
    ) -> Self:
        """
        Create an anonymous ``ResidueDefinition`` from a partially mapped SMILES.

        All non-mapped atoms are treated as leaving atoms.

        Parameters
        ----------
        smiles
            The SMILES string. All atoms except leaving atoms should be mapped.
            All leaving atoms must not be.
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        description
            An optional string describing the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        """
        molecule = Molecule.from_smiles(
            smiles,
            allow_undefined_stereo=True,
        )

        neighbours: defaultdict[int, set[int]] = defaultdict(set)
        for atom1, atom2 in molecule.nth_degree_neighbors(1):
            neighbours[atom1.molecule_atom_index].add(atom2.molecule_atom_index)
            neighbours[atom2.molecule_atom_index].add(atom1.molecule_atom_index)

        for i in range(molecule.n_atoms):
            if i not in molecule.properties["atom_map"]:
                atom = molecule.atom(i)
                atom.metadata["leaving_atom"] = True

        return cls.anon_from_molecule(
            molecule=molecule,
            description=smiles if description is None else description,
            virtual_sites=virtual_sites,
        )

    @classmethod
    def from_smiles(
        cls,
        mapped_smiles: str,
        atom_names: Mapping[int, str],
        residue_name: str,
        leaving_atoms: Collection[int] = (),
        linking_bond: BondDefinition | None = None,
        crosslink: BondDefinition | None = None,
        virtual_sites: Collection[str] = (),
        description: str | None = None,
    ) -> Self:
        """
        Create a ``ResidueDefinition`` from a mapped SMILES string.

        Parameters
        ----------
        residue_name
            The 3-letter code used to identify the residue in a PDB file. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.residue_name`
        mapped_smiles
            The SMILES string. All atoms must be explicitly included with
            contiguous mapping numbers starting at 1.
        atom_names
            Mapping from SMILES string mapping numbers to the canonical atom
            name. Note that this refers to numbers in the actual SMILES string,
            and so keys should be contiguous integers starting at 1. Atom names
            must be unique.
        leaving_atoms
            SMILES string mapping numbers for atoms that should be marked as
            leaving atoms.
        linking_bond
            The bond linking this residue to its neighbours in a polymer. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.linking_bond`
        crosslink
            See :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.crosslink`
        description
            An optional string describing the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.description`
        virtual_sites
            Virtual sites expected by the residue. See
            :py:data:`openff.toolkit.topology.pdb.ResidueDefinition.virtual_sites`
        """
        molecule = Molecule.from_mapped_smiles(
            mapped_smiles,
            allow_undefined_stereo=True,
        )
        leaving_atom_indices = {i - 1 for i in leaving_atoms}
        index_to_atom_name = {i - 1: name for i, name in atom_names.items()}

        if len(index_to_atom_name) != molecule.n_atoms:
            raise PabloError("Should be an atom name for each atom in SMILES string")
        if set(index_to_atom_name.keys()) != set(range(molecule.n_atoms)):
            raise PabloError(
                "Keys of atom_names should be contiguous integers starting at 1",
            )

        for i, atom in enumerate(molecule.atoms):
            if i in leaving_atom_indices:
                atom.metadata["leaving_atom"] = True
            atom.name = index_to_atom_name[i]

        return cls.from_molecule(
            residue_name=residue_name,
            molecule=molecule,
            linking_bond=linking_bond,
            description=mapped_smiles if description is None else description,
            crosslink=crosslink,
            virtual_sites=virtual_sites,
        )

    def to_openff_molecule(self) -> Molecule:
        """Create a ``Molecule`` representing the complete, unlinked residue."""
        molecule = Molecule()
        atoms: dict[str, int] = {}
        for atom in self.atoms:
            atoms[atom.name] = molecule.add_atom(
                atomic_number=elements.NUMBERS[atom.symbol],
                formal_charge=atom.charge,
                is_aromatic=atom.aromatic,
                stereochemistry=atom.stereo,
                name=atom.name,
                metadata={
                    "residue_name": ("" if self.residue_name is None else self.residue_name),
                    "leaving_atom": atom.leaving,
                    "substructure_atom": not atom.leaving,
                    "synonyms": " ".join(atom.synonyms),
                },
            )

        for bond in self.bonds:
            molecule.add_bond(
                atom1=atoms[bond.atom1],
                atom2=atoms[bond.atom2],
                bond_order=bond.order,
                is_aromatic=bond.aromatic,
                stereochemistry=bond.stereo,
            )

        molecule.properties.update(
            {
                "linking_bond": self.linking_bond,
                "crosslink": self.crosslink,
                "description": self.description,
            },
        )

        return molecule

    @cached_property
    def canonical_name_to_atom(self) -> dict[str, AtomDefinition]:
        """Map from each atoms' name and synonyms to the atom definition."""
        return {atom.name: atom for atom in self.atoms}

    @cached_property
    def name_to_atom(self) -> dict[str, AtomDefinition]:
        """Map from each atoms' name and synonyms to the atom definition."""
        mapping = self.canonical_name_to_atom
        canonical_names = set(mapping)
        for atom in self.atoms:
            for synonym in atom.synonyms:
                if synonym in mapping and mapping[synonym] != atom:
                    raise PabloError(
                        f"synonym {synonym} degenerately defined for canonical"
                        + f" names {mapping[synonym].name} and {atom.name} in"
                        + f" residue {self.residue_name}",
                    )
                if synonym in canonical_names:
                    raise PabloError(
                        f"synonym {synonym} of atom {atom.name} clashes with"
                        + f" another canonical name in residue {self.residue_name}",
                    )
                mapping[synonym] = atom
        return mapping

    def atoms_bonded_to(self, atom_name: str) -> Iterator[str]:
        """
        Iterator over atoms bonded to the one with the given canonical name.
        """
        yield from (bond.atom2 for bond in self.bonds_to(atom_name))

    def bonds_to(self, atom_name: str) -> Iterator[BondDefinition]:
        """
        All bonds to the given atom, ordered with ``atom1`` as the given atom.
        """
        for bond in self.bonds:
            if bond.atom1 == atom_name:
                yield bond
            if bond.atom2 == atom_name:
                yield bond.flipped()

    def _connected_leaving_atoms(
        self,
        seeds: Iterable[str],
        excluded: Iterable[str] = (),
    ) -> set[str]:
        """
        Leaving atoms reachable from ``seeds`` via bonds between leaving atoms.

        Seeds that are not leaving atoms are ignored, and atoms in ``excluded``
        are never returned or expanded past.
        """
        atoms_to_check = list(seeds)
        checked_atoms: set[str] = set(excluded)
        leaving_atoms: set[str] = set()
        while atoms_to_check:
            atom_name = atoms_to_check.pop()
            if atom_name in checked_atoms:
                continue
            checked_atoms.add(atom_name)
            if self.name_to_atom[atom_name].leaving:
                leaving_atoms.add(atom_name)
                atoms_to_check.extend(self.atoms_bonded_to(atom_name))
        return leaving_atoms

    def _leaving_fragment_of(self, linking_atom: str) -> set[str]:
        """
        The leaving atoms removed when ``linking_atom`` forms an external bond.

        The linking atom is never part of its own leaving fragment, even if it
        is itself a leaving atom for some other bond.
        """
        return self._connected_leaving_atoms(
            self.atoms_bonded_to(linking_atom),
            excluded={linking_atom},
        )

    def _leaving_fragment_with(self, leaving_atom: str) -> set[str]:
        """The connected group of leaving atoms that includes ``leaving_atom``."""
        if not self.name_to_atom[leaving_atom].leaving:
            raise PabloError(f"{leaving_atom} is not a leaving atom")
        return self._connected_leaving_atoms([leaving_atom])

    @cached_property
    def _posterior_bond_leaving_atoms(self) -> set[str]:
        return set() if self.linking_bond is None else self._leaving_fragment_of(self._posterior_bond_linking_atom)

    @cached_property
    def _prior_bond_leaving_atoms(self) -> set[str]:
        return set() if self.linking_bond is None else self._leaving_fragment_of(self._prior_bond_linking_atom)

    @cached_property
    def _crosslink_leaving_atoms(self) -> set[str]:
        return set() if self.crosslink is None else self._leaving_fragment_of(self.crosslink.atom1)

    @property
    def _prior_bond_linking_atom(self) -> str:
        if self.linking_bond is None:
            raise PabloError("not a linking residue")
        return self.linking_bond.atom2

    @property
    def _prior_bond_partner_atom(self) -> str:
        if self.linking_bond is None:
            raise PabloError("not a linking residue")
        return self.linking_bond.atom1

    @property
    def _posterior_bond_linking_atom(self) -> str:
        if self.linking_bond is None:
            raise PabloError("not a linking residue")
        return self.linking_bond.atom1

    @property
    def _posterior_bond_partner_atom(self) -> str:
        if self.linking_bond is None:
            raise PabloError("not a linking residue")
        return self.linking_bond.atom2

    @property
    def _crosslink_linking_atom(self) -> str:
        if self.crosslink is None:
            raise PabloError("not a crosslinking residue")
        return self.crosslink.atom1

    @property
    def _crosslink_partner_atom(self) -> str:
        if self.crosslink is None:
            raise PabloError("not a crosslinking residue")
        return self.crosslink.atom2

    @property
    def _can_form_prior_bond(self) -> bool:
        return (
            self.linking_bond is not None
            and self._prior_bond_linking_atom in self.canonical_name_to_atom
            and len(self._prior_bond_leaving_atoms) > 0
        )

    @property
    def _can_form_posterior_bond(self) -> bool:
        return (
            self.linking_bond is not None
            and self._posterior_bond_linking_atom in self.canonical_name_to_atom
            and len(self._posterior_bond_leaving_atoms) > 0
        )

    @property
    def _can_form_crosslink(self) -> bool:
        return (
            self.crosslink is not None
            and self.crosslink.atom1 in self.canonical_name_to_atom
            and len(self._crosslink_leaving_atoms) > 0
        )

    @cached_property
    def _linkage_combinations(self) -> tuple[_Linkages, ...]:
        """
        All valid combinations of external bonds and absent leaving atoms.

        Each absent leaving atom is accounted for exactly once: two bonds never
        share a leaving atom, and a combination never forms a bond from an atom
        that it also removes. Groups of leaving atoms that are not associated
        with any bond, which are only allowed in anonymous residues, may each
        independently be present or absent.

        Leaving atoms without an element symbol are in every returned
        ``_Linkages`` object's ``leavers`` attribute, as they are never actually
        present in the substructure.
        """
        elementless_leavers = frozenset(atom.name for atom in self.atoms if atom.leaving and atom.symbol == "")
        # (linking atom, leaving fragment) of each bond, or None if it can't form
        candidate_bonds: list[tuple[str, frozenset[str]] | None] = [
            (self._prior_bond_linking_atom, frozenset(self._prior_bond_leaving_atoms))
            if self._can_form_prior_bond
            else None,
            (
                self._posterior_bond_linking_atom,
                frozenset(self._posterior_bond_leaving_atoms),
            )
            if self._can_form_posterior_bond
            else None,
            (self._crosslink_linking_atom, frozenset(self._crosslink_leaving_atoms))
            if self._can_form_crosslink
            else None,
        ]
        unassigned_fragments = sorted(
            {frozenset(self._leaving_fragment_with(name)) for name in self._unassigned_leaving_atoms()},
            key=sorted,
        )

        combinations: list[_Linkages] = []
        for chosen_bonds in itertools.product(
            *([None] if bond is None else [None, bond] for bond in candidate_bonds),
        ):
            # prior_bond, posterior_bond, crosslink = chosen_bonds
            formed_bonds = [bond for bond in chosen_bonds if bond is not None]
            bond_leavers = frozenset(flatten(fragment for _, fragment in formed_bonds))
            if len(bond_leavers) != sum(len(fragment) for _, fragment in formed_bonds):
                # Fragments overlap, so this is an invalid set of bonds; skip
                continue

            for n_absent in range(len(unassigned_fragments) + 1):
                for absent_fragments in itertools.combinations(
                    unassigned_fragments,
                    n_absent,
                ):
                    leavers = bond_leavers.union(*absent_fragments)
                    if any(linking_atom in leavers for linking_atom, _ in formed_bonds):
                        continue
                    if not elementless_leavers.issubset(leavers):
                        continue
                    combinations.append(
                        _Linkages(
                            prior=chosen_bonds[0] is not None,
                            posterior=chosen_bonds[1] is not None,
                            crosslink=chosen_bonds[2] is not None,
                            leavers=leavers,
                        ),
                    )
        return tuple(combinations)

    def _is_isomorphic_to(self, other: Self) -> bool:
        """Chemical equality test insensitive to ordering of atoms, bonds, and vsites."""
        return all(
            [
                other.linking_bond == self.linking_bond,
                other.crosslink == self.crosslink,
                set(other.atoms) == set(self.atoms),
                set(other.bonds) == set(self.bonds),
                set(other.virtual_sites) == set(self.virtual_sites),
            ],
        )

    def deprotonated_at(
        self,
        name: str,
    ) -> Self:
        """Return a copy of ``self`` with proton ``name`` abstracted.

        The hydrogen with canonical name ``name`` is removed, and the formal
        charge of the atom bonded to it is decremented. If the named atom is not
        hydrogen, is missing, or is bonded to a number of other atoms other than
        1, ``PabloError`` is raised.
        """
        try:
            atom = self.canonical_name_to_atom[name]
        except KeyError:
            raise PabloError(f"Cannot deprotonate missing atom {name}")

        if atom.symbol != "H":
            raise PabloError(
                f"Cannot deprotonate non-hydrogen atom {name}: {atom.symbol=}",
            )

        neighbours = list(self.atoms_bonded_to(name))
        if len(neighbours) != 1:
            raise PabloError(
                f"Cannot deprotonate atom {name} bonded to {len(neighbours)} other atoms",
            )
        neighbour = neighbours[0]

        return self.replace(
            bonds=[bond for bond in self.bonds if name not in [bond.atom1, bond.atom2]],
            atoms=[
                (atom.replace(charge=atom.charge - 1) if atom.name == neighbour else atom)
                for atom in self.atoms
                if atom.name != name
            ],
            description=self.description + f" -{name}",
        )

    def protonated_at(
        self,
        heavy_atom_name: str,
        proton_name: str,
        ignore_synonym_clashes: bool = False,
    ) -> Self:
        """Return a copy of ``self`` with ``heavy_atom_name`` protonated by ``proton_name``.

        The formal charge of the atom with canonical name ``heavy_atom_name`` is
        incremented, a new hydrogen atom named ``proton_name`` is added, and a
        bond is created between the two named atoms.  If the heavy atom is
        missing or the new proton name clashes with an existing name or synonym,
        ``PabloError`` is raised. The new atom has the same value for the
        ``leaving`` attribute as the heavy atom. The synonym clash check may be
        suppressed with the ``ignore_synonym_clashes`` argument, but the
        canonical names are always checked.
        """
        try:
            heavy_atom = self.canonical_name_to_atom[heavy_atom_name]
        except KeyError:
            raise PabloError(f"Cannot protonate missing atom {heavy_atom_name}")
        if any(
            [
                (ignore_synonym_clashes and proton_name in self.canonical_name_to_atom),
                (not ignore_synonym_clashes and proton_name in self.name_to_atom),
            ],
        ):
            raise PabloError(
                f"name {proton_name} clashes with existing name in residue",
            )

        return self.replace(
            bonds=[
                *self.bonds,
                BondDefinition.with_defaults(heavy_atom_name, proton_name),
            ],
            atoms=[
                *(
                    (atom.replace(charge=atom.charge + 1) if atom.name == heavy_atom_name else atom)
                    for atom in self.atoms
                ),
                AtomDefinition.with_defaults(
                    proton_name,
                    "H",
                    leaving=heavy_atom.leaving,
                ),
            ],
            description=self.description + f" +{proton_name}",
        )

    def vary_protonation(
        self,
        *,
        acidic: Iterable[str] = (),
        # Each element specifies an atom name to remove, decrementing the formal
        # charge on the neighbouring heavy atom. Multiply bonded or non-hydrogen
        # atoms raise an error.
        basic: Iterable[tuple[str, str]] = (),
        # Each tuple specifies an atom name to protonate (increment the formal
        # charge and form a bond) and the name of the added proton
        ignore_synonym_clashes: bool = False,
        skip_errors: bool = False,
    ) -> list[Self]:
        """
        Compute all combinations of the specified protonation variants

        The first element of the returned list is guaranteed to be the unmodified
        starting residue definition; to get a list of just the new variants, use
        ``resdef.vary_protonation(...)[1:]``.

        Note that all combinations of protonations and deprotonations are
        generated; this means that if ``acidic`` has length ``n`` and ``basic``
        has length ``m``, ``2**(n+m)`` variants will be generated.

        Parameters
        ==========
        acidic
            Each element specifies an atom name to remove, decrementing the
            formal charge on the neighbouring heavy atom. Multiply bonded,
            unbonded, missing or non-hydrogen atoms raise ``PabloError`` unless
            ``skip_errors`` is ``True``.
        basic
            Each tuple specifies an atom name to protonate (increment the formal
            charge and form a bond) and the name of the added proton. Missing
            heavy atoms or new atom names that clash with existing names raise
            ``PabloError`` unless ``skip_errors`` is ``True``.
        ignore_synonym_clashes
            If set to ``True``, protons added by the ``basic`` argument may have
            names that clash with the synonyms of other atoms. This can be
            useful in the early stages of a multi-step residue definition
            patching process. Added protons may never have names that clash
            with the canonical names of other atoms.
        skip_errors
            If set to ``True``, missing, clashing, or improperly bonded atoms
            are skipped rather than raising ``PabloError``.
        """
        variants = [self]
        for proton_to_remove in acidic:
            for variant in list(variants):
                try:
                    variants.append(
                        variant.deprotonated_at(
                            proton_to_remove,
                        ),
                    )
                except PabloError as err:
                    if skip_errors:
                        continue
                    else:
                        raise err from None
        for atom_to_protonate, name_of_proton in basic:
            for variant in list(variants):
                try:
                    variants.append(
                        variant.protonated_at(
                            atom_to_protonate,
                            name_of_proton,
                            ignore_synonym_clashes=ignore_synonym_clashes,
                        ),
                    )
                except PabloError as err:
                    if skip_errors:
                        continue
                    else:
                        raise err from None
        return variants

    def with_synonyms(self, synonyms: Mapping[str, Sequence[str]]) -> Self:
        """Return a copy of self with the given synonyms added

        ``synonyms`` is a mapping from canonical atom names to its additional
        synonyms. Existing synonyms are preserved.
        """
        return self.replace(
            atoms=(
                atom.replace(
                    synonyms={
                        *atom.synonyms,
                        *synonyms.get(
                            atom.name,
                            [],
                        ),
                    },
                )
                for atom in self.atoms
            ),
        )

    def _possible_prior_bond_names_gen(self) -> Iterator[tuple[str, str]]:
        if self.linking_bond is None or self._prior_bond_linking_atom not in self.canonical_name_to_atom:
            return
        linking_atom = self.canonical_name_to_atom[self._prior_bond_linking_atom]
        for linking_name in (linking_atom.name, *linking_atom.synonyms):
            yield (self._posterior_bond_linking_atom, linking_name)

    @cached_property
    def _possible_prior_bond_names(self) -> set[tuple[str, str]]:
        return set(self._possible_prior_bond_names_gen())

    def _possible_posterior_bond_names_gen(self) -> Iterator[tuple[str, str]]:
        if self.linking_bond is None or self._posterior_bond_linking_atom not in self.canonical_name_to_atom:
            return
        linking_atom = self.canonical_name_to_atom[self._posterior_bond_linking_atom]
        for linking_name in (linking_atom.name, *linking_atom.synonyms):
            yield (linking_name, self._prior_bond_linking_atom)

    @cached_property
    def _possible_posterior_bond_names(self) -> set[tuple[str, str]]:
        return set(self._possible_posterior_bond_names_gen())

    def _possible_crosslink_bond_names_gen(self) -> Iterator[tuple[str, str]]:
        if self.crosslink is None or self.crosslink.atom1 not in self.canonical_name_to_atom:
            return
        linking_atom = self.canonical_name_to_atom[self.crosslink.atom1]
        for linking_name in (linking_atom.name, *linking_atom.synonyms):
            yield (linking_name, self.crosslink.atom2)

    @cached_property
    def _possible_crosslink_bond_names(self) -> set[tuple[str, str]]:
        return set(self._possible_crosslink_bond_names_gen())

    def _unassigned_leaving_atoms(self) -> set[str]:
        all_leaving_atoms = {atom.name for atom in self.atoms if atom.leaving}
        assigned_leaving_atoms = (
            self._prior_bond_leaving_atoms | self._posterior_bond_leaving_atoms | self._crosslink_leaving_atoms
        )
        return all_leaving_atoms.difference(assigned_leaving_atoms)

    def _to_graphs(self) -> Iterator["ResidueGraph"]:
        """
        Construct graphs of all possible arrangements of matching atoms.

        Yields one graph per element of :py:attr:`_linkage_combinations`, which
        is stored as the graph's ``attrs``. Atoms in the graphs that are not a
        part of the substructure, ie. non-physical wildcard atoms, are
        represented with element symbol ``""``. Note that this does not include
        leaving atoms that are not present in the graph at all, as they are
        removed to form a bond. Wildcard atoms that are not bonded to any
        physical atoms are also left out.
        """
        for linkages in self._linkage_combinations:
            logger.debug(f"  Generating graph for {self.description}: {linkages}")
            yield self._to_graph(linkages)

    def _to_graph(self, linkages: _Linkages) -> "ResidueGraph":
        graph: ResidueGraph = Graph(
            attrs=linkages,
            node_count_hint=len(self.atoms),
            edge_count_hint=len(self.bonds),
        )

        # Add all non-leaving atoms and the leaving atoms that are present for
        # these linkages, as well as the appropriate bonds
        nodes = {
            atom.name: atom.replace(leaving=False) if atom.leaving else atom
            for atom in self.atoms
            if atom.name not in linkages.leavers
        }
        graph.add_nodes_from(nodes.values())
        graph.add_edges_from(
            (nodes[bond.atom1], nodes[bond.atom2], bond)
            for bond in self.bonds
            if bond.atom1 in nodes and bond.atom2 in nodes
        )

        # (linking atom, bond, name of the wildcard atom for the other residue's atom)
        external_bonds: list[tuple[str, BondDefinition, str]] = []
        # Need bond_leavers to identify unassigned leaving atoms for additional_definitions
        bond_leavers: set[str] = set()
        if linkages.prior:
            assert self.linking_bond is not None
            external_bonds.append(
                (
                    self._prior_bond_linking_atom,
                    self.linking_bond,
                    self._prior_bond_partner_atom + "_PRIOR",
                ),
            )
            bond_leavers.update(self._prior_bond_leaving_atoms)
        if linkages.posterior:
            assert self.linking_bond is not None
            external_bonds.append(
                (
                    self._posterior_bond_linking_atom,
                    self.linking_bond,
                    self._posterior_bond_partner_atom + "_POSTERIOR",
                ),
            )
            bond_leavers.update(self._posterior_bond_leaving_atoms)
        if linkages.crosslink:
            assert self.crosslink is not None
            external_bonds.append(
                (
                    self._crosslink_linking_atom,
                    self.crosslink,
                    self._crosslink_partner_atom + "_CROSSLINK",
                ),
            )
            bond_leavers.update(self._crosslink_leaving_atoms)

        # A leaving atom that is absent but not removed by any bond is replaced
        # by a wildcard that may match any atom, bonded to the same core atoms
        for name in sorted(linkages.leavers - bond_leavers):
            bonds_to_core = [bond for bond in self.bonds_to(name) if not self.name_to_atom[bond.atom2].leaving]
            if len(bonds_to_core) == 0:
                continue
            wildcard_atom = AtomDefinition.with_defaults(name, "", leaving=True)
            graph.add_node(wildcard_atom)
            graph.add_edges_from((wildcard_atom, nodes[bond.atom2], bond) for bond in bonds_to_core)

        # Add the wildcard atoms (and their bonds) for the linkages
        for linking_atom, bond, partner_name in external_bonds:
            partner = AtomDefinition.with_defaults(partner_name, "", leaving=True)
            assert partner.name not in {node.name for node in graph.nodes}
            graph.add_node(partner)
            graph.add_edge(
                nodes[linking_atom],
                partner,
                bond.replace(atom1=linking_atom, atom2=partner_name),
            )

        assert graph.is_connected()
        return graph

    def visualize(
        self,
        *,
        width: int = -1,
        height: int = 300,
        highlight: Iterable[str] = (),
        label_atoms: bool | None = None,
    ) -> "IPython.core.display.SVG":
        from IPython.display import SVG

        offmol = self.to_openff_molecule()

        highlight = set(highlight)
        highlight_atoms = [i for i, atom in enumerate(offmol.atoms) if atom.name in highlight]

        deemphasize_atoms = [i for i, atom in enumerate(self.atoms) if atom.leaving]

        legend_elements: list[str] = []

        if label_atoms is None:
            label_atoms = not self.is_anonymous
        if label_atoms:
            atom_notes = {
                i: f"{'|'.join([atom.name, *atom.synonyms])}{'*' if atom.leaving else ''}"
                for i, atom in enumerate(self.atoms)
            }
        else:
            atom_notes = {}

        if self.is_anonymous:
            legend_elements.append("Anonymous Residue Definition")
            if len(deemphasize_atoms) != 0:
                legend_elements.append("(leaving atoms drawn in light grey)")
        else:
            if self.description:
                legend_elements.append(f"{self.residue_name}: {self.description}")
            else:
                legend_elements.append(f"{self.residue_name}")

            if len(deemphasize_atoms) != 0:
                legend_elements.append("(*leaving atoms, drawn in light grey)")

        bond_notes: dict[tuple[int, int], str] = {}
        linkages: list[tuple[str, str, str]] = []
        if self._can_form_posterior_bond:
            linkages.append(
                (
                    "posterior",
                    self._posterior_bond_linking_atom,
                    self._prior_bond_linking_atom,
                ),
            )
        if self._can_form_prior_bond:
            linkages.append(
                (
                    "prior",
                    self._prior_bond_linking_atom,
                    self._posterior_bond_linking_atom,
                ),
            )
        if self.crosslink is not None and self._can_form_crosslink:
            linkages.append(("crosslink", self.crosslink.atom1, self.crosslink.atom2))
        for linkage, linking_atom, partner_atom in linkages:
            bond = unwrap(
                bond
                for bond in self.bonds
                if (bond.atom1 == linking_atom and self.canonical_name_to_atom[bond.atom2].leaving)
                or (bond.atom2 == linking_atom and self.canonical_name_to_atom[bond.atom1].leaving)
            )
            atom1_idx = unwrap(i for i, atom in enumerate(offmol.atoms) if atom.name == bond.atom1)
            atom2_idx = unwrap(i for i, atom in enumerate(offmol.atoms) if atom.name == bond.atom2)

            bond_notes[atom1_idx, atom2_idx] = f"{linkage} to '{partner_atom}'"

        svg_content = draw_molecule(
            offmol,
            width=width,
            height=height,
            atom_notes=atom_notes,
            bond_notes=bond_notes,
            deemphasize_atoms=deemphasize_atoms or None,
            legend=" ".join(legend_elements),
            highlight_atoms=highlight_atoms or None,
        )
        return SVG(data=svg_content)

    @staticmethod
    def react(
        reactants: Sequence["ResidueDefinition"],
        reactant_smarts: Sequence[str],
        product_smarts: Sequence[str],
        product_residue_names: Sequence[str | None] | None = None,
        product_descriptions: Sequence[str | None] | None = None,
        product_linking_bonds: Sequence[BondDefinition | None] | None = None,
        product_crosslinks: Sequence[BondDefinition | None] | None = None,
        product_virtual_sites: Sequence[Collection[str]] | None = None,
    ) -> list[tuple["ResidueDefinition", ...]]:
        """
        Perform a SMARTS reaction on some residue definitions

        Parameters
        ==========
        reactants
            The residue definitions involved in the reaction. Names and synonyms
            for the products are taken from these. Chemical information is also
            derived from these, but may be modified by the reaction.
        reactant_smarts
            Mapped SMARTS patterns identifying atoms in the reactants that will
            be involved in the reaction. There may be more or fewer of these
            than reactants to allow for complex and intramolecular reactions.
        product_smarts
            Mapped SMARTS patterns describing any altered chemistry in the
            products. All atom mappings in the reactant smarts must be present
            in a product SMARTS. Each product SMARTS corresponds to a single
            product ``ResidueDefinition``.
        product_residue_names
            The residue names of the products. One for each product SMARTS. May
            be ``None`` or omitted, in which case the product is anonymous ---
            note that this means atom names in the reactants are discarded. If
            there are fewer residue names than product SMARTS, any unnamed
            products are made anonymous.
        product_descriptions
            The descriptions of the products. If there are fewer descriptions
            than product SMARTS, the given descriptions are assigned to the
            first products.
        product_linking_bonds
            The linking bonds of the products. If there are fewer linking bonds
            than product SMARTS, the given linking bonds are assigned to the
            first products. Must be ``None`` or omitted if the product is
            anonymous.
        product_crosslinks
            The crosslinks of the products. If there are fewer crosslinks
            than product SMARTS, the given crosslinks are assigned to the
            first products. Must be ``None`` or omitted if the product is
            anonymous.
        product_virtual_sites
            The virtual sites of the products. If there are fewer virtual sites
            than product SMARTS, the given virtual sites are assigned to the
            first products.
        """

        def validate_product_arg[T, U](
            argname: str,
            argvalue: Sequence[T | U] | None,
            nonevalue: U,
            product_value_forbidden: Sequence[bool] | None = None,
        ) -> Sequence[T | U]:
            if argvalue is None:
                argvalue = [nonevalue] * len(product_smarts)
            elif len(argvalue) < len(product_smarts):
                argvalue = list(argvalue) + [nonevalue] * (len(product_smarts) - len(argvalue))
            elif len(argvalue) > len(product_smarts):
                raise PabloError(
                    f"too many {argname}: expected at most {len(product_smarts)}",
                )

            if product_value_forbidden is not None:
                for i, (forbidden, value) in enumerate(
                    zip(product_value_forbidden, argvalue),
                ):
                    if forbidden and value is not nonevalue:
                        raise PabloError(
                            f"{argname}[{i}] is {value} but must be {nonevalue}" + " for anonymous product",
                        )

            return argvalue

        product_residue_names = validate_product_arg(
            "product_residue_names",
            product_residue_names,
            None,
        )
        product_is_anon = [name is None for name in product_residue_names]
        product_descriptions = validate_product_arg(
            "product_descriptions",
            product_descriptions,
            None,
        )
        product_linking_bonds = validate_product_arg(
            "product_linking_bonds",
            product_linking_bonds,
            None,
            product_value_forbidden=product_is_anon,
        )
        product_crosslinks = validate_product_arg(
            "product_crosslinks",
            product_crosslinks,
            None,
            product_value_forbidden=product_is_anon,
        )
        product_virtual_sites = validate_product_arg(
            "product_virtual_sites",
            product_virtual_sites,
            (),
        )

        reactant_offmols = [resdef.to_openff_molecule() for resdef in reactants]
        reaction = ".".join(reactant_smarts) + ">>" + ".".join(product_smarts)

        all_products = list(react(reactant_offmols, reaction))
        for products in all_products:
            if len(products) != len(product_smarts):
                raise PabloError(
                    f"expected {len(product_smarts)} products, got {len(products)}:"
                    + " each product_smarts should include only one fragment",
                )

        return [
            tuple(
                ResidueDefinition.from_molecule(
                    offmol,
                    residue_name=product_residue_names[i],
                    description=product_descriptions[i],
                    linking_bond=product_linking_bonds[i],
                    crosslink=product_crosslinks[i],
                    virtual_sites=product_virtual_sites[i],
                )
                if product_residue_names[i] is not None
                else ResidueDefinition.anon_from_molecule(
                    offmol,
                    description=product_descriptions[i],
                    virtual_sites=product_virtual_sites[i],
                )
                for i, offmol in enumerate(products)
            )
            for products in all_products
        ]

    @classmethod
    def _anon_from_smarts(cls, smarts: str, *, description: str = "") -> Self:
        rdsmarts = RdSmarts(smarts)
        atoms: list[AtomDefinition] = []
        atom_leftover_degrees: list[int | None] = []
        atom_available_valences: list[list[int]] = []

        def invalid_atom_smarts_exception(i: int, reason: str) -> ResidueAtomSmartsInvalidError:
            return ResidueAtomSmartsInvalidError(
                description,
                rdsmarts.atom(i)._atom.GetSmarts(),
                MolToSmarts(rdsmarts._mol),
                reason,
            )

        for i, atom in enumerate(rdsmarts.atoms):
            assert i == atom.index

            # Enforce that elements are specified uniquely with atomic number,
            # not degenerately or by elemental symbol. Disambiguates `[HD1+0]`
            atom_smarts = atom._atom.GetSmarts()
            if "#" not in atom_smarts and "*" not in atom_smarts:
                raise invalid_atom_smarts_exception(
                    i,
                    "elements must be specified by atomic number (#<n>), and wildcards by *",
                )

            # Leaving atoms can have a stand-in charge of 0, but non-leaving
            # atoms must have explicit charge
            try:
                formal_charge = atom.formal_charge
            except PabloError as e:
                if atom.symbol is None:
                    formal_charge = 0
                else:
                    raise invalid_atom_smarts_exception(
                        i,
                        "Unambiguous charge primitive (+ or -) required on atom",
                    ) from e

            atoms.append(
                AtomDefinition.with_defaults(
                    name=str(i),
                    symbol="" if atom.symbol is None else atom.symbol,
                    charge=formal_charge,
                    leaving=True if atom.symbol is None else False,
                ),
            )
            atom_leftover_degrees.append(atom.degree)

            available_valences: list[int] = []
            if atom.symbol is not None:
                available_valences.extend(_charge_corrected_valences(atom.symbol, atom.formal_charge))
            atom_available_valences.append(available_valences)
        bonds: list[BondDefinition] = []
        for bond in rdsmarts.bonds:
            if bond.order != int(bond.order) or bond.order == 0.0:
                raise ResidueBondSmartsInvalidError(
                    description,
                    bond._bond,
                    [str(bond_type) for bond_type in ORDER_TO_BOND_TYPE.values()],
                )
            atom1_idx = bond.begin_atom.index
            atom2_idx = bond.end_atom.index
            bonds.append(
                BondDefinition.with_defaults(
                    atom1=atoms[atom1_idx].name,
                    atom2=atoms[atom2_idx].name,
                    order=int(bond.order),
                ),
            )

            for i in (atom1_idx, atom2_idx):
                leftover_degree = atom_leftover_degrees[i]
                if leftover_degree is not None:
                    leftover_degree -= 1
                atom_leftover_degrees[i] = leftover_degree
                atom_available_valences[i] = [j - int(bond.order) for j in atom_available_valences[i]]
        # Now add more dummy atoms to fill out degrees
        for i, (atom, leftover_degree, available_valences) in enumerate(
            zip(
                atoms,
                atom_leftover_degrees,
                atom_available_valences,
            ),
        ):
            if atom.leaving:
                continue
            if leftover_degree is None:
                raise invalid_atom_smarts_exception(i, "Atom must have a defined degree (D primitive)")
            if leftover_degree < 0:
                raise invalid_atom_smarts_exception(
                    i,
                    f"Atom has {-leftover_degree} more bonds than permitted by its degree (D primitive)",
                )
            if leftover_degree == 0:
                if 0 not in available_valences:
                    raise invalid_atom_smarts_exception(
                        i,
                        "Atom can form no more bonds but has an invalid valence",
                    )
                continue

            acceptable_valences = [v for v in available_valences if v >= leftover_degree]
            if len(acceptable_valences) != 1:
                raise invalid_atom_smarts_exception(
                    i,
                    "Cannot uniquely satisfy valence for atom from among "
                    + f"{available_valences} in {leftover_degree} bonds",
                )
            available_valence = acceptable_valences[0]

            dummy_bond_orders = [available_valence // leftover_degree] * leftover_degree
            if available_valence == sum(dummy_bond_orders) + 1:
                dummy_bond_orders[0] += 1

            if available_valence != sum(dummy_bond_orders):
                raise invalid_atom_smarts_exception(
                    i,
                    "Cannot uniquely satisfy valence for atom from among "
                    + f"{available_valences} in {leftover_degree} bonds",
                )

            for order in dummy_bond_orders:
                dummy_idx = len(atoms)
                dummy_name = str(dummy_idx)
                atoms.append(
                    AtomDefinition.with_defaults(
                        name=dummy_name,
                        symbol="",
                        leaving=True,
                    ),
                )
                bonds.append(
                    BondDefinition.with_defaults(
                        atom1=atom.name,
                        atom2=dummy_name,
                        order=order,
                    ),
                )

        return cls(
            residue_name=None,
            description=description,
            linking_bond=None,
            crosslink=None,
            atoms=tuple(atoms),
            bonds=tuple(bonds),
            virtual_sites=(),
        )


_VALENCE_SUPPORTED_ELEMENTS: frozenset[str] = frozenset(
    {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Se", "Br", "I", "Xe"},
)
"""Elements whose valences can be inferred; metals in particular are excluded"""

_VALENCE_SUPPORTED_ALKALI_METALS: frozenset[str] = frozenset({"Li", "Na", "K", "Rb", "Cs"})
"""Alkali metals supported only as free +1 ions, as parametrized in Sage"""


def _charge_corrected_valences(symbol: str, formal_charge: int) -> list[int]:
    """
    The valences an atom of ``symbol`` with ``formal_charge`` may have.

    Charged atoms are given the valences of the isoelectronic neutral element
    (atomic number minus charge), so N+ behaves like C and O- like F. Hydrogen
    is special-cased: a charged hydrogen (a bare proton or a hydride) forms no
    bonds. Iodide is likewise a free ion, even though isoelectronic Xe can
    form bonds. Alkali metals are supported only as free +1 ions, which form
    no bonds.

    Raises
    ------
    PabloError
        If valences cannot be inferred for ``symbol``, if an alkali metal is
        not a +1 ion, or if the isoelectronic element does not exist.
    """
    if symbol in _VALENCE_SUPPORTED_ALKALI_METALS:
        if formal_charge != 1:
            raise PabloError(f"{symbol} is only supported as a free +1 ion")
        return [0]
    if symbol not in _VALENCE_SUPPORTED_ELEMENTS:
        raise PabloError(
            f"valences cannot be inferred for {symbol}; supported elements are"
            + f" {', '.join(sorted(_VALENCE_SUPPORTED_ELEMENTS))}, and"
            + f" {', '.join(sorted(_VALENCE_SUPPORTED_ALKALI_METALS))} as +1 ions",
        )
    if symbol == "H":
        return [1] if formal_charge == 0 else [0]
    if symbol == "I" and formal_charge == -1:
        # Isoelectronic Xe can form bonds, but iodide is a free ion
        return [0]

    isoelectronic_number = PERIODIC_TABLE.GetAtomicNumber(symbol) - formal_charge
    if not 1 <= isoelectronic_number <= 118:
        raise PabloError(f"charge {formal_charge:+} is not possible for {symbol}")
    return list(PERIODIC_TABLE.GetValenceList(isoelectronic_number))
