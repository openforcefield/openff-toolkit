"""
Exceptions for the PDB loader.
"""

__all__ = [
    "MissingAtomError",
    "PabloError",
    "PdbResidueMatchError",
    "ResidueAtomSmartsInvalidError",
    "ResidueBondSmartsInvalidError",
    "ResidueValidationError",
    "UnknownOrAmbiguousSerialInConectError",
]


from collections.abc import Collection

from openff.toolkit.utils.exceptions import (
    AmbiguousAtomChemicalAssignment,
    AmbiguousBondChemicalAssignment,
    OpenFFToolkitException,
    SubstructureAtomSmartsInvalid,
    SubstructureBondSmartsInvalid,
    UnassignedChemistryInPDBError,
)


class PabloError(OpenFFToolkitException, ValueError):
    """A generic Pablo error. Base class of all Pablo errors."""

    pass


class MissingAtomError(PabloError):
    """A required atom is missing from a ``ResidueDefinition``."""

    pass


class ResidueValidationError(PabloError):
    """A newly created ``ResidueDefinition`` is invalid."""

    pass


class ResidueAtomSmartsInvalidError(PabloError, SubstructureAtomSmartsInvalid):
    """An atom is invalid while generating a ResidueDefinition from a SMARTS."""


class ResidueBondSmartsInvalidError(PabloError, SubstructureBondSmartsInvalid):
    """An bond is invalid while generating a ResidueDefinition from a SMARTS."""


class PdbResidueMatchError(UnassignedChemistryInPDBError, PabloError):
    """A residue could not be matched to a residue definition while loading a file."""

    def __init__(self, msg: str):
        # Skip UnassignedChemistryInPDBError's legacy hint-building __init__
        # TODO: Remove this after legacy PDB loading methods are deleted
        super(UnassignedChemistryInPDBError, self).__init__(msg)


class UnknownOrAmbiguousSerialInConectError(PabloError):
    """While parsing a PDB file, a CONECT record has an incorrect atom serial."""

    def __init__(self, serial: str, possible_indices: Collection[int]):
        self.serial = serial
        self.possible_indices = possible_indices
        msg = f"Atom serial {serial} was found in a CONECT record, "
        if len(possible_indices) == 0:
            msg += "but no corresponding ATOM/HETATM record was found"
        else:
            msg += "but multiple corresponding ATOM/HETATM records were found "
            msg += f"(records {','.join(map(str, possible_indices))})"
        super().__init__(msg)


class AmbiguousMatchError(PabloError, AmbiguousAtomChemicalAssignment, AmbiguousBondChemicalAssignment):
    """Two matches disagree where they overlap.

    This error is raised if a residue definition can be mapped via
    `additional_definitions` to an otherwise unknown atom or bond in multiple
    chemically distinct ways.
    """

    def __init__(self, reasons: list[str]):
        self.reasons = reasons
        PabloError.__init__(
            self,
            f"resdef does not unambiguously map: {''.join(f'\n  {reason}' for reason in reasons)}",
        )
