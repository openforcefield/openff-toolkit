import dataclasses
import itertools
import logging
import math
import re
import warnings
from collections import defaultdict
from collections.abc import Callable, Collection, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from io import IOBase, TextIOBase
from os import PathLike
from pathlib import Path
from typing import IO, Any, Literal, Protocol, Self

from rdkit.Chem import GetPeriodicTable

from openff.toolkit.topology.pdb._additional_definitions import apply_additional_definitions
from openff.toolkit.topology.pdb._cif import (
    cif_floats,
    cif_ints,
    cif_opt_floats,
    cif_opt_ints,
    cif_strs,
    parse_cif,
)
from openff.toolkit.topology.pdb._exceptions import (
    PabloError,
    UnknownOrAmbiguousSerialInConectError,
    create_pdb_residue_match_error,
)
from openff.toolkit.topology.pdb._graph import Graph
from openff.toolkit.topology.pdb._matching import (
    MismatchProtocol,
    NoResidueDefinitions,
    PossibleResidueMatch,
    ResidueConectMatch,
    ResidueMatch,
    ResidueMismatch,
    SuccessfulMatch,
    only_matched,
)
from openff.toolkit.topology.pdb._rdkit import EditableRdMol, RdAtom, RdMol
from openff.toolkit.topology.pdb._utils import (
    __UNSET__,
    charge_int_or_none,
    flatten,
    no_none_in_values,
    sort_tuple,
    unwrap,
    unwrap_or_none,
)
from openff.toolkit.topology.pdb.residue import AtomDefinition, BondDefinition, ResidueDefinition

__all__ = [
    "PdbData",
]

logger = logging.getLogger(__name__)

type PdbGraph = Graph[int, tuple[int, int], None]

_CROSSLINK_DISTANCE_TOLERANCE_ANGSTROM = 0.4
"""Slack added to the sum of covalent radii when inferring crosslinks"""

_MONATOMIC_ION_ELEMENTS = frozenset(
    {
        "Li",
        "Na",
        "K",
        "Rb",
        "Cs",
        "Mg",
        "Ca",
        "Sr",
        "Ba",
        "Mn",
        "Fe",
        "Co",
        "Ni",
        "Cu",
        "Zn",
        "Cd",
        "F",
        "Cl",
        "Br",
        "I",
    },
)
"""Elements that may be inferred from the atom name of a single-atom residue"""

_POLYATOMIC_ELEMENTS = frozenset({"H", "C", "N", "O", "S", "P", "F", "I"})
"""Single-letter elements that may be inferred from the first letter of an atom name"""


def _element_from_atom_name(name: str, monatomic: bool) -> str:
    """
    Guess an element symbol from a PDB atom name, or return ``""``.

    See :py:meth:`PdbData.infer_elements_from_names` for the rules.
    """
    # Leading letters after any leading digits, e.g. "Na" from "Na+" or "HB" from "1HB2"
    letters = unwrap(re.findall(r"^[0-9]*([A-Za-z]*)", name))
    if monatomic:
        if len(letters) >= 2 and letters[:2].capitalize() in _MONATOMIC_ION_ELEMENTS:
            return letters[:2].capitalize()
        if len(letters) == 1 and letters.upper() in _MONATOMIC_ION_ELEMENTS:
            return letters.upper()
        return ""
    if letters[:2].upper() in {"CL", "BR"}:
        return letters[:2].capitalize()
    first = letters[:1].upper()
    return first if first in _POLYATOMIC_ELEMENTS else ""


@dataclass
class PdbData:
    src_filename: str | None = None
    line_no: list[int] = field(default_factory=list[int])
    model: list[int | None] = field(default_factory=list[int | None])
    serial: list[str] = field(default_factory=list[str])
    name: list[str] = field(default_factory=list[str])
    alt_loc: list[str] = field(default_factory=list[str])
    res_name: list[str] = field(default_factory=list[str])
    chain_id: list[str] = field(default_factory=list[str])
    res_seq: list[str] = field(default_factory=list[str])
    i_code: list[str] = field(default_factory=list[str])
    x: list[float] = field(default_factory=list[float])
    y: list[float] = field(default_factory=list[float])
    z: list[float] = field(default_factory=list[float])
    occupancy: list[float] = field(default_factory=list[float])
    temp_factor: list[float] = field(default_factory=list[float])
    element: list[str] = field(default_factory=list[str])
    charge: list[int | None] = field(default_factory=list[int | None])
    terminated: list[bool] = field(default_factory=list[bool])
    res_idx: list[int] | None = None
    serial_to_index: defaultdict[str, list[int]] = field(
        default_factory=lambda: defaultdict(list),
    )
    conects: list[set[int]] = field(default_factory=list[set[int]])
    """The ith set contains atom indices CONECTed to atom index i"""
    cryst1_a: float | None = None
    cryst1_b: float | None = None
    cryst1_c: float | None = None
    cryst1_alpha: float | None = None
    cryst1_beta: float | None = None
    cryst1_gamma: float | None = None
    strict: bool = False
    """True to read in strict, spec-compliant mode, False to use common extensions.

    Extensions include:
    - hexadecimal extensions for atom serials and residue sequence numbers that
    do not fit in the fixed column format
    - missing charge column indicates unknown charge, not 0
    - residue name may extend into column 21 iff the reside name has 4
    non-whitespace characters"""
    _cursor: int = 0
    """Line number currently being read"""

    def __repr__(self) -> str:
        return (
            f"PdbData.from_file({self.src_filename!r})"
            if self.src_filename is not None
            else f"<PdbData with {len(self.name)} records>"
        )

    @classmethod
    def from_file(
        cls,
        path: str | PathLike[str],
        format: Literal["PDB", "CIF", None] = None,
    ) -> Self:
        """
        Create a ``PdbData`` object by reading from a file.

        Parameters
        ----------
        path
            The path to the PDB file
        format
            Which format to interpret the file as. (default: infer from file
            name extension)
        """
        path = Path(path)
        if format is None:
            format = "CIF" if path.suffix.lower() == ".cif" else "PDB"
        with open(path) as f:
            ret = cls.from_file_object(f, format=format)
        ret.src_filename = str(path)
        return ret

    @classmethod
    def from_file_object(
        cls,
        file: IO[str] | TextIOBase | IO[bytes] | IOBase,
        format: Literal["PDB", "CIF"] = "PDB",
    ) -> Self:
        """
        Create a ``PdbData`` object by reading from a file-like object.

        Parameters
        ----------
        file
            A file-like object containing PDB data
        format
            Which format to interpet the file as
        """
        lines = [(line if isinstance(line, str) else line.decode()) for line in file.readlines()]
        if format.upper() == "PDB":
            return cls.parse_pdb(lines)
        elif format.upper() == "CIF":
            return cls.parse_cif(lines)
        else:
            raise PabloError(f"format must be one of 'PDB' or 'CIF', not {format!r}")

    @classmethod
    def parse_cif(cls, lines: Iterable[str]) -> Self:
        if isinstance(lines, (str)):
            lines = [lines]
        block = unwrap(parse_cif("\n".join(lines)))

        logger.warning(
            "PDBx/mmCIF files may include chemical information that Pablo ignores."
            + " For details, see 'How Pablo loads PDB files' in the docs.",
        )

        n_atom_sites = len(block["_atom_site.id"])

        model_strs = block.get("_atom_site.pdbx_PDB_model_num")
        occupancy_strs = block.get("_atom_site.occupancy")
        temp_factor_strs = block.get("_atom_site.B_iso_or_equiv")

        data = cls(
            strict=True,
            cryst1_a=unwrap_or_none(cif_opt_floats(block["_cell.length_a"])),
            cryst1_b=unwrap_or_none(cif_opt_floats(block["_cell.length_b"])),
            cryst1_c=unwrap_or_none(cif_opt_floats(block["_cell.length_c"])),
            cryst1_alpha=unwrap_or_none(cif_opt_floats(block["_cell.angle_alpha"])),
            cryst1_beta=unwrap_or_none(cif_opt_floats(block["_cell.angle_beta"])),
            cryst1_gamma=unwrap_or_none(cif_opt_floats(block["_cell.angle_gamma"])),
            model=([None] * n_atom_sites if model_strs is None else cif_opt_ints(model_strs)),
            serial=cif_strs(block["_atom_site.id"]),
            name=cif_strs(block["_atom_site.label_atom_id"]),
            alt_loc=cif_strs(block["_atom_site.label_alt_id"]),
            chain_id=cif_strs(block["_atom_site.label_asym_id"]),
            res_seq=cif_strs(block["_atom_site.label_seq_id"]),
            i_code=cif_strs(block["_atom_site.pdbx_PDB_ins_code"]),
            x=cif_floats(block["_atom_site.Cartn_x"]),
            y=cif_floats(block["_atom_site.Cartn_y"]),
            z=cif_floats(block["_atom_site.Cartn_z"]),
            occupancy=([1.0] * n_atom_sites if occupancy_strs is None else cif_floats(occupancy_strs)),
            temp_factor=([0.0] * n_atom_sites if temp_factor_strs is None else cif_floats(temp_factor_strs)),
            element=cif_strs(block["_atom_site.type_symbol"]),
            charge=cif_opt_ints(block["_atom_site.pdbx_formal_charge"]),
            line_no=cif_ints(block["_atom_site.id.__pablo__line_no"]),
            # TODO: See if we can improve the following
            terminated=[False] * n_atom_sites,
            conects=[set()] * n_atom_sites,
        )

        if "_atom_site.label_comp_id" in block:
            data.res_name = cif_strs(block["_atom_site.label_comp_id"])
        else:
            residues = [
                (res_seq, res_name, chain_id)
                for res_seq, res_name, chain_id in zip(
                    block["_pdbx_poly_seq_scheme.seq_id"],
                    block["_pdbx_poly_seq_scheme.mon_id"],
                    block["_pdbx_poly_seq_scheme.asym_id"],
                )
            ]
            model_residues = list(residues)
            res_seq, res_name, chain_id = model_residues.pop(0)
            prev_model: type[__UNSET__] | int | None = __UNSET__
            for i, (this_res_seq, this_chain_id, this_model) in enumerate(
                zip(data.res_seq, data.chain_id, data.model, strict=True),
            ):
                # Reset model_residues on new model
                if prev_model is not __UNSET__ and prev_model != this_model:
                    model_residues = list(residues)
                    res_seq, res_name, chain_id = model_residues.pop(0)
                # Pop the next residue off the stack when the residue changes
                if this_res_seq != res_seq or this_chain_id != chain_id:
                    res_seq, res_name, chain_id = model_residues.pop(0)
                # Raise an error if we skip a residue
                if this_res_seq != res_seq or this_chain_id != chain_id:
                    this_serial = data.serial[i]
                    this_line_no = data.line_no[i]
                    raise PabloError(
                        "Could not identify residue name" + f" for atom serial {this_serial} (l{this_line_no})",
                    )
                data.res_name.append(res_name)
                prev_model = this_model

        # TODO: CONECT record equivalent

        return data

    @classmethod
    def parse_pdb(cls, lines: Sequence[str], strict: bool = False) -> Self:
        """
        Parse PDB file lines into a new ``PdbData`` object.

        Parameters
        ----------
        lines
            An iterable of strings containing the lines from a PDB file
        strict
            Whether to enforce strict PDB format compliance
        """
        model_n = None
        data = cls(strict=strict)
        for i, line in enumerate(lines):
            data._cursor = i + 1
            if line.startswith("MODEL "):
                model_n = int(line[10:14])
            if line.startswith("ENDMDL "):
                model_n = None
            if line.startswith(("ATOM  ", "HETATM")):
                data._append_coord_line(line)
                data.model[-1] = model_n
            if line.startswith("TER   "):
                data.terminated[-1] = True
            if line.startswith("CRYST1"):
                data.cryst1_a = float(line[6:15])
                data.cryst1_b = float(line[15:24])
                data.cryst1_c = float(line[24:33])
                data.cryst1_alpha = float(line[33:40])
                data.cryst1_beta = float(line[40:47])
                data.cryst1_gamma = float(line[47:54])

        data._cursor = 0

        # Read all CONECT records
        data.conects = cls._process_conects(
            lines,
            data.serial_to_index,
            data.conects,
            data.model,
        )

        return data

    def to_pdb_str(self) -> str:
        lines: list[str] = []
        if self.cryst1_a is not None:
            lines.append(
                f"CRYST1{self.cryst1_a:>9.3f}{self.cryst1_b:>9.3f}{self.cryst1_c:>9.3f}"
                + f"{self.cryst1_alpha:>7.2f}{self.cryst1_beta:>7.2f}{self.cryst1_gamma:>7.2f}"
                + " P 1           1",
            )
        prev_model = None
        prev_res = None
        prev_term = False
        for (
            (model, serial, name, alt_loc),
            (res_name, chain_id, res_seq, i_code),
            (x, y, z, occupancy, temp_factor),
            (element, charge, terminated),
        ) in zip(
            zip(self.model, self.serial, self.name, self.alt_loc),
            zip(self.res_name, self.chain_id, self.res_seq, self.i_code),
            zip(self.x, self.y, self.z, self.occupancy, self.temp_factor),
            zip(self.element, self.charge, self.terminated),
        ):
            residue_info = (model, res_name, chain_id, res_seq, i_code)
            if residue_info != prev_res and prev_term:
                lines.append("TER")
            if model != prev_model:
                if prev_model is not None:
                    lines.append("ENDMDL")
                lines.append(f"MODEL     {model}")

            if charge is None or charge == 0:
                formatted_charge = "  "
            elif 0 < charge < 10:
                formatted_charge = f"+{charge}"
            elif -10 < charge < 0:
                formatted_charge = f"-{-charge}"
            else:
                raise ValueError(f"cannot format charge {charge}")

            if len(name) < 4:
                name = " " + name

            assert len(element) <= 2

            if res_name in {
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
            }:
                record = "ATOM"
            else:
                record = "HETATM"

            lines.append(
                f"{record:<6.6}{serial:>5} {name:<4.4s}{alt_loc:1.1s}"
                + f"{res_name:<4.4s}{chain_id:1.1s}{res_seq:>4}{i_code:1.1s}"
                + f"   {x:>8.3f}{y:>8.3f}{z:>8.3f}{occupancy:>6.2f}{temp_factor:>6.2f}"
                + f"          {element:>2.2s}{formatted_charge}",
            )

            prev_model = model
            prev_res = residue_info
            prev_term = terminated

        if prev_model is not None:
            lines.append("ENDMDL")
        if prev_term:
            lines.append("TER")

        for a, bs in enumerate(self.conects):
            if len(bs) != 0:
                b1, b2, b3, b4, *_ = [*(self.serial[b] for b in bs), "", "", "", ""]
                lines.append(f"CONECT{self.serial[a]:>5}{b1:>5}{b2:>5}{b3:>5}{b4:>5}")

        lines.append("END\n")
        return "\n".join(lines)

    @property
    def n_atoms(self) -> int:
        """The number of ATOM/HETATM records in the first model"""
        try:
            first_model = self.model[0]
        except IndexError:
            return 0
        return sum(1 for model in self.model if model == first_model)

    def _append_coord_line(self, line: str):
        """
        Append data from an ATOM or HETATM line to the internal data structures.

        Parameters
        ----------
        line
            An ATOM or HETATM line from a PDB file
        """
        for field_ in dataclasses.fields(self):
            value = getattr(self, field_.name)
            if hasattr(value, "append"):
                value.append(__UNSET__)
                assert value[-1] is __UNSET__

        self.line_no[-1] = self._cursor
        self.model[-1] = None
        self.serial[-1] = line[6:11].strip()
        self.serial_to_index[self.serial[-1]].append(len(self.serial) - 1)
        self.name[-1] = line[12:16].strip()
        self.alt_loc[-1] = line[16].strip() or ""
        self.res_name[-1] = (
            line[17:20].strip() if self.strict or any(char.isspace() for char in line[17:21]) else line[17:21]
        )
        self.chain_id[-1] = line[21].strip() if line[21].strip() else " "
        self.res_seq[-1] = line[22:26].strip()
        self.i_code[-1] = line[26].strip() if line[26].strip() else " "
        self.x[-1] = float(line[30:38])
        self.y[-1] = float(line[38:46])
        self.z[-1] = float(line[46:54])
        self.occupancy[-1] = float(line[54:60])
        self.temp_factor[-1] = float(line[60:66])
        self.element[-1] = line[76:78].strip()
        self.charge[-1] = charge_int_or_none(line[78:80].strip(), strict=self.strict)
        self.terminated[-1] = False
        self.conects[-1] = set()

        # Ensure we've assigned a value to every field
        for field_ in dataclasses.fields(self):
            value = getattr(self, field_.name)
            if hasattr(value, "append"):
                assert value[-1] is not __UNSET__

    @staticmethod
    def _process_conects(
        lines: Iterable[str],
        serial_to_index: dict[str, list[int]],
        conects: list[set[int]],
        model: Sequence[int | None],
    ) -> list[set[int]]:
        """
        Process CONECT records from the lines of a PDB file.

        This method processes CONECT records while supporting multiple models in
        the PDB file. Each atom serial number used in CONECT records should
        appear no more than once per model, ensuring unambiguous connectivity.
        PDB files that violate this invariant (e.g., having the same serial used
        for multiple atoms within a single model) raise
        ``UnknownOrAmbiguousSerialInConectError``.

        Parameters
        ----------
        lines
            An iterable of strings containing the lines from a PDB file
        serial_to_index
            Mapping from atom serial numbers to their indices in the data
            structure
        conects
            List of sets representing connectivity for each atom. The ith set
            contains the atom indices connected to atom ``i``.
        model
            Sequence indicating which model each atom belongs to

        Returns
        -------
        list[set[int]]
            Updated connectivity information as a list of sets
        """
        for line in lines:
            if line.startswith("CONECT"):
                # a is the serial of the first atom in the conect, we need its indices
                a = line[6:11].strip()
                a_idcs = serial_to_index.get(a, [])

                # Conects are usually provided once for multi-model files
                # Each serial in CONECT records should appear exactly once per
                # model
                a_models = [model[i] for i in a_idcs]
                if len(set(a_models)) != len(a_models):
                    raise UnknownOrAmbiguousSerialInConectError(a, a_idcs)

                for a_idx, a_model in zip(a_idcs, a_models):
                    for start, stop in [(11, 16), (16, 21), (21, 26), (26, 31)]:
                        if len(line.strip()) <= start:
                            continue

                        b = line[start:stop].strip()

                        b_idcs = [i for i in serial_to_index.get(b, []) if model[i] == a_model]
                        if len(b_idcs) != 1:
                            raise UnknownOrAmbiguousSerialInConectError(b, b_idcs)
                        b_idx = b_idcs[0]

                        conects[a_idx].add(b_idx)
                        conects[b_idx].add(a_idx)
        return conects

    def infer_elements_from_names(self) -> None:
        """
        Fill in missing element symbols from atom names, in place.

        Every atom with an empty element column is given an element guessed
        from its name, whatever residue it is in. This makes graph-based
        matching against ``additional_definitions`` possible for files that
        omit the element column.

        Leading digits are ignored. In residues with a single atom, the name is
        read as an ion: a two-letter symbol is tried first, then a name that is
        a single letter. Otherwise, names starting with ``CL`` or ``BR`` are
        read as chlorine or bromine, and any other name by its first letter.
        Only elements common in biomolecular simulations are inferred; names
        that do not lead to one, such as CHARMM's ``SOD``, are left empty so
        that matching fails rather than silently misidentifying the atom.
        """
        for residue in self.residue_indices:
            for i in residue:
                if self.element[i] == "":
                    self.element[i] = _element_from_atom_name(self.name[i], monatomic=len(residue) == 1)

    def infer_crosslinks_from_coordinates(
        self,
        residue_library: Mapping[str, Collection[ResidueDefinition]],
    ) -> None:
        """
        Add CONECT records for crosslinks within bonding distance, in place.

        Candidate crosslinking atoms are those named as the crosslinking atom
        (or a synonym of it) by a definition of their residue in
        ``residue_library`` that can form a crosslink, in residues from which
        every atom of that crosslink's leaving fragment is missing. Two candidates in
        different residues are bonded if their definitions describe the same
        crosslink from opposite ends and they are closer than the sum of their
        covalent radii plus a tolerance of 0.4 Å. Atoms that already appear in
        any CONECT record are left alone, so the file's own connectivity always
        takes precedence. Periodic images are not considered.

        The new bonds are added as CONECT records, so the usual CONECT
        machinery then applies: a residue whose crosslinking atom has a
        synthesised CONECT record must form that crosslink, which for example
        rules out a deprotonated cysteine when two sulfurs are bonded.

        Raises
        ------
        PabloError
            If a candidate atom is within bonding distance of more than one
            compatible partner.

        Parameters
        ----------
        residue_library
            The residue library that will be used to match the residues.
        """
        # Atom index -> (residue index, possible crosslinks, element symbol)
        candidates: dict[int, tuple[int, set[BondDefinition], str]] = {}
        for res_idx, residue in enumerate(self.residue_indices):
            try:
                definitions = residue_library[self.res_name[residue[0]]]
            except KeyError:
                continue
            residue_atom_names = {self.name[i] for i in residue}
            for resdef in definitions:
                if resdef.crosslink is None or not resdef._can_form_crosslink:
                    continue
                leaving_names = {
                    name
                    for leaving_atom in resdef._crosslink_leaving_atoms
                    for name in (leaving_atom, *resdef.canonical_name_to_atom[leaving_atom].synonyms)
                }
                if not residue_atom_names.isdisjoint(leaving_names):
                    continue
                linking_atom = resdef.canonical_name_to_atom[resdef.crosslink.atom1]
                linking_names = {linking_atom.name, *linking_atom.synonyms}
                for i in residue:
                    if self.name[i] in linking_names and len(self.conects[i]) == 0:
                        _, crosslinks, _ = candidates.setdefault(i, (res_idx, set(), linking_atom.symbol))
                        crosslinks.add(resdef.crosslink)

        periodic_table = GetPeriodicTable()
        partners: dict[int, list[int]] = defaultdict(list)
        for i, j in itertools.combinations(sorted(candidates), 2):
            res_i, crosslinks_i, symbol_i = candidates[i]
            res_j, crosslinks_j, symbol_j = candidates[j]
            if res_i == res_j or self.model[i] != self.model[j]:
                continue
            if not any(crosslink.flipped() in crosslinks_j for crosslink in crosslinks_i):
                continue
            cutoff = (
                periodic_table.GetRcovalent(symbol_i)
                + periodic_table.GetRcovalent(symbol_j)
                + _CROSSLINK_DISTANCE_TOLERANCE_ANGSTROM
            )
            distance = math.dist(
                (self.x[i], self.y[i], self.z[i]),
                (self.x[j], self.y[j], self.z[j]),
            )
            if distance < cutoff:
                partners[i].append(j)
                partners[j].append(i)

        ambiguous = {i: js for i, js in partners.items() if len(js) > 1}
        if ambiguous:
            details = "; ".join(
                f"line {self.line_no[i]} is within bonding distance of lines "
                + ", ".join(str(self.line_no[j]) for j in js)
                for i, js in sorted(ambiguous.items())
            )
            raise PabloError(f"Could not infer crosslinks from coordinates unambiguously: {details}")

        for i, (j,) in partners.items():
            logger.info(f"Inferred crosslink between lines {self.line_no[i]} and {self.line_no[j]}")
            self.conects[i].add(j)

    def _allowed_alt_locs(self) -> set[str]:
        unique_alt_locs = set(self.alt_loc)
        if len(unique_alt_locs) == 1:
            return unique_alt_locs
        else:
            return {"", "A"}

    @property
    def residue_indices(self) -> Iterator[tuple[int, ...]]:
        """
        Get an iterator over the indices of atoms belonging to each residue.

        Yields
        ------
        A tuple of atom indices representing a single residue
        """
        if len(self.model) == 0:
            return
        first_model: int | None = self.model[0]
        indices = []
        prev = None
        res_idx = 0
        self.res_idx = []

        # TODO: Support alt-locs as alternate conformers
        allowed_alt_locs = self._allowed_alt_locs()
        assert len(allowed_alt_locs) == 1 or allowed_alt_locs == {"", "A"}
        if allowed_alt_locs == {"", "A"}:
            warnings.warn(
                "Alt loc support is limited; only empty or 'A' alt locs will be read",
            )

        for atom_idx, (alt_loc, terminated, *residue_info) in enumerate(
            zip(
                self.alt_loc,
                self.terminated,
                self.model,
                self.res_name,
                self.chain_id,
                self.res_seq,
                self.i_code,
                strict=True,
            ),
        ):
            if alt_loc not in allowed_alt_locs:
                # TODO: Improve this res_idx behavior
                self.res_idx.append(res_idx)
                continue
            if residue_info[0] != first_model:
                # TODO: Support multi-model files
                warnings.warn(
                    "Multi-model files not supported; topology will reflect first model",
                )
                break
            if prev == residue_info or prev is None or len(indices) == 0:
                indices.append(atom_idx)
            else:
                yield tuple(indices)
                res_idx += 1
                indices = [atom_idx]

            self.res_idx.append(res_idx)

            if terminated:
                yield tuple(indices)
                indices = []
                res_idx += 1

            prev = residue_info

        if len(indices) > 0:
            yield tuple(indices)

    def subset_matches_residue(
        self,
        res_atom_idcs: Collection[int],
        residue_definition: ResidueDefinition,
    ) -> Sequence[PossibleResidueMatch]:
        """
        Check if a set of atom indices matches a given residue definition.

        This performs a name-based match; connectivity-based matches occur
        later. Virtual sites are strictly enforced to match the residue
        definition exactly - missing or extra virtual sites will cause a
        mismatch. A successful match is returned for each combination of
        linkages its missing atoms allow; otherwise, a single mismatch is
        returned.

        Parameters
        ----------
        res_atom_idcs
            Indices of atoms in the PDB file to check for matching
        residue_definition
            The residue definition to match against
        """
        # Raise an error if the match would be empty - this way the
        # return value's truthiness always reflects whether there was a match
        if len(res_atom_idcs) == 0:
            raise PabloError("cannot match empty res_atom_idcs")

        logger.debug(f"  Attempting match against {residue_definition.description}")

        # Drop virtual sites
        unmatched_vsites = list(residue_definition.virtual_sites)
        matched_vsite_indices: list[int] = []
        res_atom_idcs_without_vsites: list[int] = []
        for i in tuple(res_atom_idcs):
            name = self.name[i]
            if name in residue_definition.virtual_sites:
                try:
                    unmatched_vsites.pop(unmatched_vsites.index(name))
                except (ValueError, IndexError):
                    reason = f"Required virtual site {name} appeared too many times"
                    logger.debug("    Match failed: " + reason)
                    return [
                        ResidueMismatch(
                            residue_definition=residue_definition,
                            index_to_atomdef={j: None for j in res_atom_idcs},
                            reason=reason,
                        ),
                    ]
                else:
                    matched_vsite_indices.append(i)
            else:
                res_atom_idcs_without_vsites.append(i)
        if len(unmatched_vsites) != 0:
            reason = f"Required virtual sites not found in PDB file: {', '.join(unmatched_vsites)}"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef={i: None for i in res_atom_idcs},
                    reason=reason,
                ),
            ]
        if len(matched_vsite_indices) != 0:
            logger.info(
                f"    Match to {residue_definition.description} dropped virtual sites on",
            )
            logger.info(
                f"    lines {', '.join(str(self.line_no[j]) for j in matched_vsite_indices)}",
            )
        res_atom_idcs = res_atom_idcs_without_vsites

        # Skip definitions with too few atoms
        if len(residue_definition.atoms) < len(res_atom_idcs):
            reason = f"Too few atoms in residue definition ({len(residue_definition.atoms)} < {len(res_atom_idcs)})"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef={i: None for i in res_atom_idcs},
                    reason=reason,
                ),
            ]

        # Skip non-(cross)linking definitions with the wrong number of atoms
        if (
            residue_definition.linking_bond is None
            and residue_definition.crosslink is None
            and len(
                residue_definition.atoms,
            )
            != len(res_atom_idcs)
        ):
            reason = "No links and wrong number of atoms"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef={i: None for i in res_atom_idcs},
                    reason=reason,
                ),
            ]

        # Get the map from the indices to the canonical names
        index_to_atomdef = {i: residue_definition.name_to_atom.get(self.name[i], None) for i in res_atom_idcs}
        if not no_none_in_values(index_to_atomdef):
            matched_atoms = {atom.name for atom in index_to_atomdef.values() if atom is not None}
            unmatched_indices = [i for i, atom in index_to_atomdef.items() if atom is None]
            expected_atoms = [atom for atom in residue_definition.atoms if atom.name not in matched_atoms]
            expected = "; ".join(
                sorted(
                    (
                        atom.name + (" or synonyms " if atom.synonyms else "") + ", ".join(atom.synonyms)
                        for atom in expected_atoms
                    ),
                    key=len,
                ),
            )
            reason = (
                "Unknown atom names: "
                + ", ".join(self.name[i] for i in unmatched_indices)
                + f" (expected {expected}"
                + (
                    "; different number of atoms were expected than were"
                    + " unmatched"
                    + (" - check protonation state" if all("H" in atom.name for atom in expected_atoms) else "")
                    if len(expected_atoms) != len(unmatched_indices)
                    else ""
                )
                + ")"
            )

            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef=index_to_atomdef,
                    reason=reason,
                ),
            ]

        matched_atoms = {atom.name for atom in index_to_atomdef.values()}

        # Fail to match if any atoms in PDB file got matched to more than one name
        if len(matched_atoms) != len(res_atom_idcs):
            reason = "Atom definition matched multiple PDB coordinate records"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef=index_to_atomdef,
                    reason=reason,
                ),
            ]

        # This assert should be guaranteed by the above
        assert set(index_to_atomdef.keys()) == set(res_atom_idcs)

        # Check that elements match, but tolerate missing columns and wrong case
        if any(
            self.element[i] != "" and self.element[i].lower() != atom.symbol.lower()
            for i, atom in index_to_atomdef.items()
        ):
            reason = "Element mismatch"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef=index_to_atomdef,
                    reason=reason,
                ),
            ]

        # PDB files can not be trusted; ignore charges.
        # # Check that charges match, but tolerate missing columns
        # if any(
        #     self.charge[i] is not None and self.charge[i] != atom.charge
        #     for i, atom in index_to_atomdef.items()
        # ):
        #     logger.debug("    Match failed: Charge mismatch")
        #     return None

        missing_atoms = [atom for atom in residue_definition.atoms if atom.name not in matched_atoms]
        if any(not atom.leaving for atom in missing_atoms):
            reason = "Expected atoms are missing: "
            reason += ", ".join(
                sorted({atom.name for atom in missing_atoms if not atom.leaving}),
            )
            unmatched_indices = [i for i in res_atom_idcs_without_vsites if i not in index_to_atomdef]
            if len(unmatched_indices) > 0:
                # This should be unreachable, but just in case
                reason += f" (unmatched atoms: {', '.join(self.name[i] for i in unmatched_indices)})"
            else:
                reason += " (all present atoms were matched)"
            logger.debug("    Match failed: " + reason)
            return [
                ResidueMismatch(
                    residue_definition=residue_definition,
                    index_to_atomdef=index_to_atomdef,
                    reason=reason,
                ),
            ]

        matches = ResidueMatch.create_split(
            residue_definition,
            dict(index_to_atomdef),
            tuple(matched_vsite_indices),
        )
        for match in matches:
            if isinstance(match, ResidueMatch):
                logger.debug(f"    Match succeeded with {match.linkages}")
                self.set_linkages_from_conects(match)
            else:
                logger.debug(f"    Match failed: {match.reason}")
        return matches

    def set_linkages_from_conects(self, match: ResidueMatch) -> None:
        posterior_bond = match.residue_definition.linking_bond
        prior_bond = None if posterior_bond is None else posterior_bond.flipped()
        for bond, expect_link, set_func, set_partner_first in [
            (prior_bond, match.expects_prior_bond, match.set_prior_bond, True),
            (
                posterior_bond,
                match.expects_posterior_bond,
                match.set_posterior_bond,
                False,
            ),
            # (
            #     match.residue_definition.crosslink,
            #     match.expects_crosslink,
            #     match.set_crosslink,
            # ),
        ]:
            if bond is None or not expect_link:
                continue

            linking_name = bond.atom1
            partner_name = bond.atom2

            linking_atom_idx = match.canonical_atom_name_to_index[linking_name]
            conect_partners = [
                (self.name[i], i)
                for i in self.conects[linking_atom_idx]
                if self.name[i] == partner_name and i not in match.res_atom_idcs
            ]
            if len(conect_partners) > 1:
                i = match.prototype_index
                res = f"{self.chain_id[i]}:{self.res_name[i]}{self.res_seq[i]}"
                line = self.line_no[i]
                logger.info(
                    "    Multiple possible prior linking bond partners"
                    + f" found in CONECT records for residue {res} ({line})",
                )
                continue
            elif len(conect_partners) != 1:
                continue

            ((_, partner_atom_idx),) = conect_partners
            logger.debug(
                f"    Unique linking bond {(partner_atom_idx, linking_atom_idx)} "
                + f"found in CONECT records; setting with {set_func.__name__}",
            )
            if set_partner_first:
                set_func(partner_atom_idx, linking_atom_idx)
            else:
                set_func(linking_atom_idx, partner_atom_idx)

    @cached_property
    def atom_idx_to_res_idx(self) -> dict[int, int]:
        """
        A mapping from atom indices to their corresponding residue index.
        """
        value: dict[int, int] = {}
        for res_idx, atom_indices in enumerate(self.residue_indices):
            for atom_idx in atom_indices:
                value[atom_idx] = res_idx
        return value

    def get_name_based_matches(
        self,
        residue_library: Mapping[str, Collection[ResidueDefinition]],
    ) -> Iterator[list[PossibleResidueMatch]]:
        """
        Get possible matches for residues based on their names.

        A list of possible residue matches is yielded for each residue in the
        PDB file.

        Parameters
        ----------
        residue_library
            A mapping from residue names to their possible definitions
        """
        for res_atom_idcs in self.residue_indices:
            prototype_index = res_atom_idcs[0]
            res_name = self.res_name[prototype_index]
            logger.info(f"Beginning name-based match of {res_name} {res_atom_idcs}")
            logger.debug(
                f"  Atom names are ({', '.join(self.name[i] for i in res_atom_idcs)})",
            )

            matches = [
                match
                for residue_definition in residue_library.get(res_name, [])
                for match in self.subset_matches_residue(
                    res_atom_idcs,
                    residue_definition,
                )
            ]
            if len(matches) > 0:
                yield matches
            else:
                yield [
                    NoResidueDefinitions(
                        residue_definition=res_name,
                        index_to_atomdef={i: None for i in res_atom_idcs},
                    ),
                ]

    @staticmethod
    def _get_prev_next(
        i: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> tuple[Sequence[PossibleResidueMatch], Sequence[PossibleResidueMatch]]:
        """
        Get the previous and next matches for a given residue index.

        Parameters
        ----------
        i
            The current residue index
        all_matches
            All possible matches for each residue

        Returns
        -------
        (this_matches, next_matches)
            A tuple containing the previous and next matches
        """
        prev_matches: Sequence[PossibleResidueMatch] = () if i == 0 else all_matches[i - 1]
        next_matches: Sequence[PossibleResidueMatch] = () if len(all_matches) <= i + 1 else all_matches[i + 1]
        return prev_matches, next_matches

    def rescue_partial_matches_with_conect_records(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Attempt to rescue partial matches using CONECT records.

        Parameters
        ----------
        this_res_idx
            The index of the current residue
        all_matches
            All possible matches for each residue
        """
        this_matches = all_matches[this_res_idx]
        prev_matches, next_matches = self._get_prev_next(this_res_idx, all_matches)

        # Don't try to rescue if there is a successful name-based match
        if any(isinstance(match, SuccessfulMatch) for match in this_matches):
            yield from this_matches
            return

        logger.info(
            f"Beginning link-based match of {self.res_name[this_matches[0].prototype_index]} "
            + f"{this_matches[0].res_atom_idcs}",
        )

        res_atom_idcs = this_matches[0].res_atom_idcs

        # in conects, node data is the pdb index, edge data is the sorted
        # pdb indices of the two atoms in the CONECT record
        # bonds to other residues are ignored - we'll deal with them later
        conects: PdbGraph = Graph()
        conects.add_nodes_from(res_atom_idcs)
        external_conects: list[tuple[int, int]] = []
        for pdb_idx in res_atom_idcs:
            for j in self.conects[pdb_idx]:
                if j not in res_atom_idcs:
                    external_conects.append((pdb_idx, j))
                    continue
                conects.add_edge(
                    pdb_idx,
                    j,
                    sort_tuple((pdb_idx, j)),
                    tolerate_existing=True,
                )

        # Skip potentially exponential VF2 graph match if match certainly can't be rescued
        if not conects.is_connected():
            logger.info(
                "  Skipping link-based match: CONECT records do not connect all atoms in the residue",
            )
            yield from this_matches
            return

        for match in this_matches:
            # Always yield the original mismatch as a record that this rescue
            # took place
            yield match
            if not isinstance(match, ResidueMismatch):
                # Only attempt to rescue ResidueMismatch
                continue

            resdef = match.residue_definition
            logger.debug(f"  Attempting to rescue {resdef.description}")
            if len(resdef.virtual_sites) != 0:
                # No CONECT-based matches for resdefs with virtual sites
                # TODO: Implement this?
                logger.debug("    REJECTED: Virtual sites not supported")
                continue

            # Check that there are roughly the right number of atoms
            if len(res_atom_idcs) < resdef.n_core_atoms or len(res_atom_idcs) > resdef.n_expected_atoms:
                logger.debug(
                    "    REJECTED: Wrong number of atoms "
                    + f"({len(res_atom_idcs)} should be in "
                    + f"[{resdef.n_core_atoms}, {resdef.n_expected_atoms}])",
                )
                continue

            logger.debug("    Compiling bonds graph")
            # Build up a graph of the internal bonds we expect from the residue definition
            bonds = Graph[AtomDefinition, BondDefinition, None]()
            bonds.add_nodes_from(resdef.atoms)
            bonds.add_edges_from(
                (resdef.name_to_atom[bond.atom1], resdef.name_to_atom[bond.atom2], bond) for bond in resdef.bonds
            )

            logger.debug(f"    {bonds.n_nodes=} {conects.n_nodes=}")
            if bonds.is_subgraph_of(conects):
                logger.debug("    subgraph exists without node matcher")
            else:
                logger.debug("    subgraph does not exist without node matcher")

            # Iterate over subgraphs of bonds that match all of conects
            logger.debug(
                "    Find matching subgraphs",
            )
            rescued: bool = False
            for mapping_idx, mapping in enumerate(
                bonds.get_mappings(
                    conects,
                    node_matcher=lambda b, c: (
                        self.element[c].upper() == b.symbol.upper()
                        and (
                            (self.name[c] in (b.name, *b.synonyms) and not resdef.is_anonymous)
                            or (self.charge[c] is None and not self.strict)
                            or ((self.charge[c] or 0) == b.charge)
                        )
                    ),
                    subgraph=True,  # Look for a subgraph of bonds isomorphic to conects
                    induced=True,  # CONECT records must all be present to find a match
                ),
            ):
                mapping = {v: k for k, v in mapping.items()}
                logger.debug(
                    f"      mapping_{mapping_idx}={ {i: atom.name for i, atom in mapping.items()}!r}",
                )
                assert set(mapping) == set(match.res_atom_idcs)

                # Check that all missing atoms are leaving atoms
                # This is done before missing_atoms is created so that any can
                # short circuit (5x speedup worst case)
                if any(not atom.leaving for atom in resdef.atoms if atom not in mapping.values()):
                    logger.debug(
                        "        REJECTED: Missing atoms are not leaving atoms",
                    )
                    continue

                missing_atoms = {atom for atom in resdef.atoms if atom not in mapping.values()}
                logger.debug(f"      {missing_atoms=}")

                # Check that the CONECTs between this residue and another are
                # compatible with this mapping
                prior_conects: list[tuple[int, int]] = []
                posterior_conects: list[tuple[int, int]] = []
                crosslink_conects: list[tuple[int, int]] = []
                unknown_conects: list[tuple[int, int]] = []
                for pdb_idx, j in external_conects:
                    j_name = self.name[j]
                    i_name = mapping[pdb_idx].name
                    logger.debug(
                        f"        {pdb_idx, j}: {(i_name, j_name)} {len(prev_matches)=} {len(next_matches)=}",
                    )
                    logger.debug(f"          {resdef._possible_prior_bond_names=}")
                    logger.debug(f"          {resdef._possible_posterior_bond_names=}")
                    logger.debug(
                        f"          {resdef._possible_crosslink_bond_names=}",
                    )
                    if (
                        len(prev_matches) > 0
                        and j in prev_matches[0].res_atom_idcs
                        and (j_name, i_name) in resdef._possible_prior_bond_names
                    ):
                        logger.debug("          prior")
                        prior_conects.append((j, pdb_idx))
                    elif (
                        len(next_matches) > 0
                        and j in next_matches[0].res_atom_idcs
                        and (i_name, j_name) in resdef._possible_posterior_bond_names
                    ):
                        logger.debug("          posterior")
                        posterior_conects.append((pdb_idx, j))
                    elif (i_name, j_name) in resdef._possible_crosslink_bond_names:
                        logger.debug("          crosslink")
                        crosslink_conects.append((pdb_idx, j))
                    else:
                        logger.debug("          unknown")
                        unknown_conects.append((pdb_idx, j))
                logger.debug(f"      {unknown_conects=}")
                logger.debug(f"      {posterior_conects=}")
                logger.debug(f"      {prior_conects=}")
                logger.debug(f"      {crosslink_conects=}")

                # Every CONECT to another residue must be explained by exactly
                # one bond
                if (
                    len(unknown_conects) > 0
                    or len(posterior_conects) > 1
                    or len(prior_conects) > 1
                    or len(crosslink_conects) > 1
                ):
                    logger.debug(
                        "        REJECTED: Interresidue CONECT records are not explained by any bond",
                    )
                    continue

                variants = ResidueConectMatch.create_split(resdef, mapping)
                matches = [variant for variant in variants if isinstance(variant, ResidueConectMatch)]
                if not matches:
                    mismatch = unwrap(variant for variant in variants if isinstance(variant, ResidueMismatch))
                    logger.debug(f"        REJECTED: {mismatch.reason}")
                    continue

                for variant in matches:
                    # A CONECT to another residue requires the variant to form that
                    # bond; an expected bond without a CONECT is inferred later
                    if (
                        (crosslink_conects and not variant.expects_crosslink)
                        or (posterior_conects and not variant.expects_posterior_bond)
                        or (prior_conects and not variant.expects_prior_bond)
                    ):
                        logger.debug(
                            f"        REJECTED {variant.linkages}: Interresidue CONECT records "
                            + "not compatible with missing leaving atoms",
                        )
                        continue

                    if bool(crosslink_conects):
                        variant.set_crosslink(*unwrap(crosslink_conects))
                    if bool(posterior_conects):
                        variant.set_posterior_bond(*unwrap(posterior_conects))
                    if bool(prior_conects):
                        variant.set_prior_bond(*unwrap(prior_conects))
                    # Yield multiple residue matches for multiple mappings and let
                    # the remaining filters sort it out; if we end up with multiple
                    # matches at the end of filtering, then we couldn't
                    # unambiguously rescue this match
                    logger.debug(f"        ACCEPTED {variant.linkages}")
                    rescued = True
                    yield variant

            if not rescued:
                logger.debug("    REJECTED: no mappings matched")

    def _in_unidentified_residue(
        self,
        atom_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> bool:
        """Whether the residue containing ``atom_idx`` has no successful matches."""
        assert self.res_idx is not None
        residue_matches = all_matches[self.res_idx[atom_idx]]
        return len(residue_matches) > 0 and not any(residue_match.is_match for residue_match in residue_matches)

    def _link_polymer_bond(
        self,
        match: ResidueMatch,
        *,
        direction: str,
        linking_name: str,
        existing: tuple[int, int] | None,
        set_bond: Callable[[int, int], None],
        orient: Callable[[int, int], tuple[int, int]],
        other_linkage_bond_idcs: Callable[[ResidueMatch], tuple[int, int] | None],
        neighbour_supported_bonds: dict[BondDefinition, int],
        terminated: bool,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> str | None:
        """
        Set the polymer bond ``match`` expects, or return why it can't be formed.

        Parameters
        ----------
        match
            The match that expects the bond
        direction
            ``"previous"`` or ``"next"``, for messages
        linking_name
            Canonical name of the linking atom in ``match``
        existing
            The bond already set on this side of ``match``, if any
        set_bond
            Sets the bond on this side of ``match``
        orient
            Maps ``(linking_idx, partner_idx)`` to this side's bond order; its
            own inverse
        other_linkage_bond_idcs
            Gets the bond a partner match has set towards this residue
        neighbour_supported_bonds
            Map from linking bonds the neighbour supports to the PDB index of
            the neighbour's linking atom
        terminated
            Whether a TER record separates this residue from the neighbour
        all_matches
            All possible matches for each residue

        Returns
        -------
        str | None
            The reason the match should be rejected, or ``None`` if the bond
            was set or was already valid
        """
        assert self.res_idx is not None

        if existing is not None:
            existing_linking, existing_partner = orient(*existing)
            if existing_linking in self.conects[existing_partner] and (
                self._in_unidentified_residue(existing_partner, all_matches)
                or any(
                    isinstance(partner_match, ResidueMatch) and other_linkage_bond_idcs(partner_match) == existing
                    for partner_match in all_matches[self.res_idx[existing_partner]]
                )
            ):
                logger.debug(
                    f"    Valid bond to {direction} residue already set from CONECT records",
                )
                return None

        linking_idx = match.canonical_atom_name_to_index.get(linking_name)
        if linking_idx is None:
            return f"Bond to {direction} residue expected but linking atom is missing"

        linking_bond = match.residue_definition.linking_bond
        if linking_bond in neighbour_supported_bonds and not terminated:
            partner_idx = neighbour_supported_bonds[linking_bond]
        else:
            partner_idx = unwrap_or_none(
                j for j in self.conects[linking_idx] if self._in_unidentified_residue(j, all_matches)
            )
            if partner_idx is not None:
                logger.debug(
                    f"    Bond to {direction} residue taken from CONECT record to unidentified residue",
                )

        if partner_idx is None:
            if linking_bond not in neighbour_supported_bonds:
                return f"Bond to {direction} residue expected but not supported by neighbor"
            return f"Bond to {direction} residue expected but cannot form polymer bond across TER record"

        bond_idcs = orient(linking_idx, partner_idx)
        if existing is not None and existing != bond_idcs:
            return f"Multiple inconsistent bonds to {direction} residue identified"
        set_bond(*bond_idcs)
        return None

    def identify_polymer_linkages(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Identify linkages between neighbouring residues of a polymer chain.

        This method determines whether adjacent residues in a chain can be
        linked by examining the connectivity, implied by which leaving atoms are
        missing from the match, of the this and the neighbouring residues'
        matches. ``TER`` records are treated as strict boundaries - no polymer
        linkage (prior or posterior bond) can form across them.

        Parameters
        ----------
        this_res_idx
            The index of the current residue
        all_matches
            All possible matches for each residue
        """
        this_matches = all_matches[this_res_idx]
        prev_matches, next_matches = self._get_prev_next(this_res_idx, all_matches)

        res_atom_idcs = this_matches[0].res_atom_idcs
        if len(list(only_matched(this_matches))) != 0:
            logger.info(
                f"Beginning link-based match of {self.res_name[this_matches[0].prototype_index]} {res_atom_idcs}",
            )
        else:
            yield from this_matches
            return
        assert self.res_idx is not None
        # neighbour_supported_posterior_bonds and
        # neighbour_supported_prior_bonds are maps from possible linking
        # bonds in this residue to the atom index (in the neighbouring
        # residue) where the linking atom can be found
        neighbour_supported_posterior_bonds: dict[BondDefinition, int] = {
            next_match.residue_definition.linking_bond: next_match.canonical_atom_name_to_index[
                next_match.residue_definition._prior_bond_linking_atom
            ]
            for next_match in only_matched(next_matches)
            if isinstance(next_match, ResidueMatch)
            and next_match.residue_definition.linking_bond is not None
            and next_match.expects_prior_bond
        }
        neighbour_supported_prior_bonds: dict[BondDefinition, int] = {
            prev_match.residue_definition.linking_bond: prev_match.canonical_atom_name_to_index[
                prev_match.residue_definition._posterior_bond_linking_atom
            ]
            for prev_match in only_matched(prev_matches)
            if isinstance(prev_match, ResidueMatch)
            and prev_match.residue_definition.linking_bond is not None
            and prev_match.expects_posterior_bond
        }

        valid_next_matches = list(only_matched(next_matches))
        neighbours_support_molecule_end = (
            any(
                (next_match.prior_bond_idcs is not None and next_match.prior_bond_idcs[0] not in res_atom_idcs)
                or not next_match.expects_prior_bond
                for next_match in valid_next_matches
            )
            or len(valid_next_matches) == 0
        )
        valid_prev_matches = list(only_matched(prev_matches))
        neighbours_support_molecule_start = (
            any(
                (prev_match.posterior_bond_idcs is not None and prev_match.posterior_bond_idcs[1] not in res_atom_idcs)
                or not prev_match.expects_posterior_bond
                for prev_match in valid_prev_matches
            )
            or len(valid_prev_matches) == 0
        )
        prev_residue_terminated = len(prev_matches) > 0 and self.terminated[prev_matches[0].prototype_index]
        this_residue_terminated = self.terminated[this_matches[0].prototype_index]
        if len(list(only_matched(this_matches))) != 0:
            logger.debug(
                f"  {neighbour_supported_posterior_bonds=}",
            )
            logger.debug(
                f"  {neighbour_supported_prior_bonds=}",
            )
            logger.debug(
                f"  {neighbours_support_molecule_end=}",
            )
            logger.debug(
                f"  {neighbours_support_molecule_start=}",
            )
        for match in this_matches:
            if not isinstance(match, ResidueMatch):
                yield match
                continue
            logger.debug(
                f"  Attempting link-based match against {match.residue_definition.description}",
            )
            if match.expects_prior_bond:
                reason = self._link_polymer_bond(
                    match,
                    direction="previous",
                    linking_name=match.residue_definition._prior_bond_linking_atom,
                    existing=match.prior_bond_idcs,
                    set_bond=match.set_prior_bond,
                    orient=lambda linking, partner: (partner, linking),
                    other_linkage_bond_idcs=lambda m: m.posterior_bond_idcs,
                    neighbour_supported_bonds=neighbour_supported_prior_bonds,
                    terminated=prev_residue_terminated,
                    all_matches=all_matches,
                )
            elif not neighbours_support_molecule_start:
                reason = "Bond to previous residue not expected but required by neighbor"
            else:
                reason = None

            if reason is None:
                if match.expects_posterior_bond:
                    reason = self._link_polymer_bond(
                        match,
                        direction="next",
                        linking_name=match.residue_definition._posterior_bond_linking_atom,
                        existing=match.posterior_bond_idcs,
                        set_bond=match.set_posterior_bond,
                        orient=lambda linking, partner: (linking, partner),
                        other_linkage_bond_idcs=lambda m: m.prior_bond_idcs,
                        neighbour_supported_bonds=neighbour_supported_posterior_bonds,
                        terminated=this_residue_terminated,
                        all_matches=all_matches,
                    )
                elif not neighbours_support_molecule_end:
                    reason = "Bond to next residue not expected but required by neighbor"

            if reason is not None:
                logger.debug(f"    Match failed: {reason}")
                yield match.reject(reason)
                continue

            logger.debug("    Accepted")
            yield match

    def filter_on_crosslinks(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Identify crosslinks between residues and filter out broken crosslinks.

        Parameters
        ----------
        this_res_idx : int
            The index of the current residue
        all_matches : Sequence[Sequence[PossibleResidueMatch]]
            All possible matches for each residue
        """
        this_matches = all_matches[this_res_idx]

        # Check for crosslinks
        # TODO: This could be simplified if we required crosslinking atoms not to have synonyms
        if len(list(only_matched(this_matches))) != 0:
            logger.info(
                f"Assigning crosslinks for {self.res_name[this_matches[0].prototype_index]} "
                + f"{this_matches[0].res_atom_idcs}",
            )
        else:
            yield from this_matches
            return
        for match in this_matches:
            if not isinstance(match, ResidueMatch):
                yield match
                continue
            logger.debug(
                f"  Attempting crosslink-based match against {match.residue_definition.description}",
            )
            if match.crosslink_idcs is not None:
                # This match's crosslink has already been assigned
                logger.debug(
                    "    Skipping (crosslink already assigned)",
                )
                yield match
                continue
            if not match.expects_crosslink:
                logger.debug(
                    "    Skipping (crosslink not expected)",
                )
                yield match
                continue
            this_crosslink_def = match.residue_definition.crosslink
            if this_crosslink_def is None:
                # No crosslink defined for this match
                logger.debug(
                    "    Skipping (crosslink not expected 2: electric boogaloo)",
                )
                yield match
                continue
            this_crosslink_atom_idx = match.canonical_atom_name_to_index[this_crosslink_def.atom1]

            this_crosslink_conects = self.conects[this_crosslink_atom_idx]
            for other_crosslink_atom_idx in this_crosslink_conects:
                logger.debug(
                    f"    checking possible partner {other_crosslink_atom_idx}",
                )
                other_crosslink_res_idx = self.atom_idx_to_res_idx[other_crosslink_atom_idx]
                other_matches = list(all_matches[other_crosslink_res_idx])
                for other_match in other_matches:
                    if not isinstance(other_match, ResidueMatch):
                        continue
                    logger.debug(
                        f"      in {other_match.residue_definition.description}",
                    )
                    other_crosslink_def = other_match.residue_definition.crosslink
                    other_crosslink_atom_canonical_name = other_match.atom(
                        other_crosslink_atom_idx,
                    ).name
                    if (
                        other_match.expects_crosslink
                        and other_crosslink_def is not None
                        and other_crosslink_def.flipped() == this_crosslink_def
                        and other_crosslink_def.atom1 == other_crosslink_atom_canonical_name
                    ):
                        logger.debug(
                            "        crosslink found!",
                        )
                        # We've found a crosslink!
                        # TODO: What if there are multiple possible crosslinks?
                        #       ATM the last one is assigned, then rejected
                        #       because the other CONECT records are not
                        #       satisfied
                        match.set_crosslink(
                            this_crosslink_atom_idx,
                            other_crosslink_atom_idx,
                        )
                        other_match.set_crosslink(
                            other_crosslink_atom_idx,
                            this_crosslink_atom_idx,
                        )
            if match.expects_crosslink and match.crosslink_idcs is None:
                yield match.reject(
                    "crosslink expected but no matching crosslink partner could be found",
                )
            else:
                yield match

    def match_additional_definitions(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
        additional_definitions: Iterable[ResidueDefinition],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Attempt to match additional definitions against unmatched residues.

        Parameters
        ----------
        this_res_idx
            The index of the current residue
        all_matches
            All possible matches for each residue
        additional_definitions
            Additional residue definitions to match against
        """
        this_matches = all_matches[this_res_idx]

        yield from this_matches
        if not any(this_matches):
            logger.info(
                "Matching additional_substructures to "
                + f"{self.res_name[this_matches[0].prototype_index]} "
                + f"{this_matches[0].res_atom_idcs}",
            )
            res_atom_idcs = this_matches[0].res_atom_idcs
            for residue_definition in additional_definitions:
                yield from self.subset_matches_residue(
                    res_atom_idcs,
                    residue_definition,
                )
            logger.debug(
                "  Done",
            )

    def filter_on_conect_records(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Filter out matches that are inconsistent with existing CONECT records.

        Parameters
        ----------
        this_res_idx
            The index of the current residue
        all_matches
            All possible matches for each residue
        """
        this_matches = all_matches[this_res_idx]

        logger.info(
            "Filtering matches on CONECT records for "
            + f"{self.res_name[this_matches[0].prototype_index]} {this_matches[0].res_atom_idcs}",
        )
        for match in this_matches:
            if not isinstance(match, ResidueMatch):
                yield match
                continue

            logger.debug(
                f"  Checking match {match.description}",
            )

            expected_bonds: set[tuple[int, int]] = set()
            for bond in match.residue_definition.bonds:
                try:
                    atom1_idx = match.canonical_atom_name_to_index[bond.atom1]
                    atom2_idx = match.canonical_atom_name_to_index[bond.atom2]
                except KeyError:
                    # Bond is for a missing leaving atom
                    continue
                expected_bonds.add(sort_tuple((atom1_idx, atom2_idx)))
            if match.crosslink_idcs is not None:
                expected_bonds.add(sort_tuple(match.crosslink_idcs))
            if match.prior_bond_idcs is not None:
                expected_bonds.add(sort_tuple(match.prior_bond_idcs))
            if match.posterior_bond_idcs is not None:
                expected_bonds.add(sort_tuple(match.posterior_bond_idcs))

            found_conects = set(
                flatten((sort_tuple((i, j)) for j in self.conects[i]) for i in match.res_atom_idcs),
            )
            if not found_conects.issubset(expected_bonds):
                logger.debug(
                    "    REJECTED: CONECT record but no bond",
                )
                yield match.reject(
                    "found CONECT record that could not be matched with a bond",
                )
            else:
                logger.debug(
                    "    ACCEPTED",
                )
                yield match

    def choose_polymer_bonds(
        self,
        this_res_idx: int,
        all_matches: Sequence[Sequence[PossibleResidueMatch]],
    ) -> Iterator[PossibleResidueMatch]:
        """
        Choose whether to form bonds between residues where it is still ambiguous.

        If residues are "adjacent" and capable of forming links, matches that
        don't link them are rejected; if they're not "adjacent", those that do
        attempt to form links are rejected. Residues ``a`` and ``b`` are
        considered adjacent if their interresidue bond is a CONECT record, or if
        ``b``'s ``ATOM``/``HETATM`` records immediately follow ``a``'s, there is
        no ``TER`` record between ``a`` and ``b``, and ``a`` and ``b`` have the
        same chain identifier.

        Parameters
        ----------
        this_res_idx
            The index of the current residue
        all_matches
            All possible matches for each residue
        """
        this_matches = all_matches[this_res_idx]
        prev_matches, next_matches = self._get_prev_next(this_res_idx, all_matches)

        # TODO: Nail down the definition of "Adjacent"
        logger.info(
            "Filtering matches for polymer linkages in "
            + f"{self.res_name[this_matches[0].prototype_index]} {this_matches[0].res_atom_idcs}",
        )

        this_ptype_idx = next(iter(this_matches)).prototype_index
        prev_ptype_idx = prev_matches[0].prototype_index if len(prev_matches) > 0 else None
        next_ptype_idx = next_matches[0].prototype_index if len(next_matches) > 0 else None

        this_chain = self.chain_id[this_ptype_idx]
        prev_chain = self.chain_id[prev_ptype_idx] if prev_ptype_idx is not None else None
        next_chain = self.chain_id[next_ptype_idx] if next_ptype_idx is not None else None

        this_terminated = self.terminated[this_ptype_idx]
        prev_terminated = self.terminated[prev_ptype_idx] if prev_ptype_idx is not None else True

        can_form_prior_bond = any(
            m.prior_bond_idcs is not None for m in only_matched(this_matches) if isinstance(m, ResidueMatch)
        )
        can_form_posterior_bond = any(
            m.posterior_bond_idcs is not None for m in only_matched(this_matches) if isinstance(m, ResidueMatch)
        )

        prev_is_adjacent = (
            prev_ptype_idx is not None and prev_chain is not None and prev_chain == this_chain and not prev_terminated
        )
        next_is_adjacent = (
            next_ptype_idx is not None and next_chain is not None and next_chain == this_chain and not this_terminated
        )

        logger.debug(
            f"  {can_form_prior_bond=}",
        )
        logger.debug(
            f"  {can_form_posterior_bond=}",
        )
        logger.debug(
            f"  {prev_is_adjacent=}",
        )
        logger.debug(
            f"  {next_is_adjacent=}",
        )

        for match in this_matches:
            if not isinstance(match, ResidueMatch):
                yield match
                continue

            logger.debug(
                f"  Checking {match.description}",
            )

            current_match_forms_prior_bond = match.prior_bond_idcs is not None
            current_match_forms_posterior_bond = match.posterior_bond_idcs is not None

            this_prev_is_adjacent = prev_is_adjacent
            this_next_is_adjacent = next_is_adjacent
            if match.prior_bond_idcs is not None and not this_prev_is_adjacent:
                prior_a, prior_b = match.prior_bond_idcs
                this_prev_is_adjacent = prior_a in self.conects[prior_b]
            if match.posterior_bond_idcs is not None and not this_next_is_adjacent:
                posterior_a, posterior_b = match.posterior_bond_idcs
                this_next_is_adjacent = posterior_a in self.conects[posterior_b]

            if can_form_prior_bond and this_prev_is_adjacent and not current_match_forms_prior_bond:
                reason = "adjacent residues in unterminated chain can be linked"
                logger.debug(
                    f"    REJECTED: {reason}",
                )
                yield match.reject(reason)
                continue
            elif can_form_prior_bond and not this_prev_is_adjacent and current_match_forms_prior_bond:
                reason = "non-adjacent residues in unterminated chain cannot be linked"
                logger.debug(
                    f"    REJECTED: {reason}",
                )
                yield match.reject(reason)
                continue
            if can_form_posterior_bond and this_next_is_adjacent and not current_match_forms_posterior_bond:
                reason = "adjacent residues in unterminated chain can be linked"
                logger.debug(
                    f"    REJECTED: {reason}",
                )
                yield match.reject(reason)
                continue
            elif can_form_posterior_bond and not this_next_is_adjacent and current_match_forms_posterior_bond:
                reason = "non-adjacent residues in unterminated chain cannot be linked"
                logger.debug(
                    f"    REJECTED: {reason}",
                )
                yield match.reject(reason)
                continue
            if match:
                logger.debug(
                    "    ACCEPTED",
                )
            yield match

    def match_residues(
        self,
        residue_library: Mapping[str, Collection[ResidueDefinition]],
        additional_definitions: Iterable[ResidueDefinition],
    ) -> list[list[PossibleResidueMatch]]:
        """
        Match residues in the PDB file against a database of known residues.

        Returns all residue matches, failed or successful, for each residue. The
        outer returned list has one element for each residue in the PDB file.
        The inner lists may have variable lengths based on the number of matches
        that were attempted against that residue, but each element in any inner
        list matches the same ``ATOM``/``HETATM`` records.

        This method performs a multi-stage process to match residues:

        1. Identify residues in the PDB file by grouping atoms based on their
           residue name, residue sequence number, chain ID, and insertion code.
           TER records (which terminate both residues and chains) act as strict boundaries.
        2. Perform initial atom name-based matching against the residue database.
           Virtual sites are strictly enforced to match exactly - missing or extra
           virtual sites will cause a mismatch.
        3. Use CONECT records for connectivity, element, and formal charge-based matching
           for residues that found no name-based matches; ambiguous cases raise errors.
        4. Identify and filter by polymer linkages (for peptides, nucleic acids, etc.).
           TER records prevent polymer linkages from forming across them.
        5. Perform crosslink identification and filtering for residues like cysteine
           that can form disulfide bonds.
        6. Match against ``additional_substructures`` for any residues with no matches
           in the residue database.
        7. Filter by CONECT records to ensure internal connectivity matches expectations;
           missing CONECT records are accepted where possible.
        8. Choose appropriate polymer bonds between adjacent residues when it is still ambiguous;
           TER records prevent linkages from forming across them.
        9. Attempt to match unknown molecules against unmatched residues.

        Parameters
        ----------
        residue_library
            A mapping from residue names to their possible definitions
        additional_definitions
            Additional substructure definitions to match against the graph of
            unmatched atoms.

        Returns
        -------
        list[list[PossibleResidueMatch]]
            A nested list structure containing the matching results. The outer list has one
            element for each residue in the PDB file, while each inner list contains all
            possible matches (both successful and unsuccessful) for that residue.
        """
        matches = list(self.get_name_based_matches(residue_library))

        class Filter(Protocol):
            def __call__(
                self,
                this_res_idx: int,
                all_matches: Sequence[Sequence[PossibleResidueMatch]],
            ) -> Iterator[PossibleResidueMatch]: ...

        match_filters: list[Filter] = [
            # functools.partial(
            #     self.match_additional_definitions,
            #     additional_definitions=additional_definitions,
            # ),
            self.rescue_partial_matches_with_conect_records,
            self.identify_polymer_linkages,
            self.filter_on_crosslinks,
            self.filter_on_conect_records,
            self.choose_polymer_bonds,
        ]
        for match_filter in match_filters:
            matches = [
                list(
                    match_filter(
                        this_res_idx=i,
                        all_matches=matches,
                    ),
                )
                for i, _ in enumerate(matches)
            ]
        logger.info("------")
        return matches

    def get_successful_matches(
        self,
        residue_library: Mapping[str, Collection[ResidueDefinition]],
        additional_definitions: Sequence[ResidueDefinition],
    ) -> list[SuccessfulMatch]:
        """
        Get one successful match for each residue in the PDB file, or raise an error.

        Parameters
        ----------
        residue_library
            A mapping from residue names to their possible definitions
        additional_definitions
            Additional substructure definitions to match against the graph of
            unmatched atoms.
        """
        logger.info(
            "Getting all residue matches",
        )

        # List of residue matches, one per residue. This list has one residue
        # match for each residue in the PDB file iff every residue could be
        # identified
        residues: list[SuccessfulMatch] = []
        errors: list[list[MismatchProtocol] | list[SuccessfulMatch]] = []
        all_residues_successful = True
        check_additional_definitions: bool | None = None
        unmatched_atoms: set[int] = set()
        for possible_residue_matches in self.match_residues(
            residue_library,
            additional_definitions,
        ):
            logger.info(
                "  Checking errors for "
                + f"{self.res_name[possible_residue_matches[0].prototype_index]} "
                + f"{possible_residue_matches[0].res_atom_idcs}",
            )

            matches: list[SuccessfulMatch] = []
            mismatches: list[MismatchProtocol] = []
            for possible_match in possible_residue_matches:
                if isinstance(possible_match, SuccessfulMatch):
                    matches.append(possible_match)
                else:
                    mismatches.append(possible_match)

            if len(matches) == 0:
                logger.debug(
                    "    POSSIBLE FAILURE: no successful matches",
                )
                # No matches, PDB loading has failed
                all_residues_successful = False
                unmatched_atoms.update(mismatches[0].res_atom_idcs)
                if check_additional_definitions is None:
                    check_additional_definitions = True
                errors.append(mismatches)
            elif len(matches) == 1:
                logger.debug(
                    "    SUCCESS: 1 successful match",
                )
                # 1 match, this residue has succeeded
                residues.append(unwrap(matches))
            elif all(a.agrees_with(b) for a, b in itertools.pairwise(matches)):
                logger.debug(
                    "    SUCCESS: multiple matches with consistent chemistry",
                )
                # Multiple matches that specify identical chemistry, this residue has succeeded
                residues.append(next(iter(matches)))
            else:
                logger.debug(
                    "    FAILURE: multiple matches with inconsistent chemistry; PDB loading has failed",
                )
                # Multiple matches that specify different chemistry, PDB loading has failed
                all_residues_successful = False
                check_additional_definitions = False
                unmatched_atoms.update(mismatches[0].res_atom_idcs)
                errors.append(matches)

        if all_residues_successful:
            logger.info(
                "All residues successfully matched",
            )
            return residues

        if check_additional_definitions:
            logger.info(f"Checking additional definitions {additional_definitions}")
            additional_matches = apply_additional_definitions(
                self,
                residues,
                additional_definitions,
            )
            unmatched_atoms -= {
                i
                for match in additional_matches
                for i in match.res_atom_idcs
                if match.index_to_atomdef[i].symbol != ""
            }
            all_matches = residues + additional_matches

            expected_bonds = {sort_tuple((i, j)) for i, js in enumerate(self.conects) for j in js}
            matched_bonds = {sort_tuple((i, j)) for match in all_matches for i, j in match.bond_indices()}
            logging.debug(
                "expected bonds between lines: "
                + f"{[(self.line_no[i], self.line_no[j]) for i, j in sorted(expected_bonds)]}",
            )
            logging.debug(
                "found bonds between lines: "
                + f"{[(self.line_no[i], self.line_no[j]) for i, j in sorted(matched_bonds)]}",
            )
            unmatched_bonds: set[tuple[int, int]] = expected_bonds - matched_bonds

            if len(unmatched_atoms) == 0 and len(unmatched_bonds) == 0:
                return all_matches
            else:
                raise create_pdb_residue_match_error(
                    data=self,
                    errors=errors,
                    additional_definitions=additional_definitions,
                    additional_matches=additional_matches,
                    unmatched_pdb_idcs=unmatched_atoms,
                    unmatched_pdb_conects=unmatched_bonds,
                    residue_library=residue_library,
                )

        raise create_pdb_residue_match_error(
            data=self,
            errors=errors,
            additional_definitions=additional_definitions,
            residue_library=residue_library,
        )

    def matches_to_rdmol(
        self,
        matches: Iterable[SuccessfulMatch],
        *,
        use_canonical_names: bool = False,
    ) -> RdMol:
        rdmol = EditableRdMol()
        allowed_alt_locs = self._allowed_alt_locs()
        pdb_idcs = {i for i in range(self.n_atoms) if self.alt_loc[i] in allowed_alt_locs}
        bonds: dict[tuple[int, int], BondDefinition] = {}
        """{(pdb_idx_1, pdb_idx_2): bond_order, ...}"""
        atoms: dict[int, tuple[AtomDefinition, SuccessfulMatch]] = {}
        """{pdb_idx: (atom_definition, match), ...}"""

        logger.info("Begin collating chemical information from matches")
        for match in matches:
            logger.debug(
                f"  collating {match.residue_definition.description} with {match.canonical_atom_name_to_index}",
            )
            for vsite in match.vsite_idcs:
                pdb_idcs.remove(vsite)

            keep_bonds_with_atoms: set[int] = set()

            for i, atom in match.index_to_atomdef.items():
                if i in atoms:
                    continue
                keep_bonds_with_atoms.add(i)
                if atom.symbol == "":
                    continue
                atoms[i] = (atom, match)
                pdb_idcs.remove(i)

            for bond in match.residue_definition.bonds:
                atom1 = match.canonical_atom_name_to_index.get(bond.atom1)
                atom2 = match.canonical_atom_name_to_index.get(bond.atom2)
                if (
                    atom1 is not None
                    and atom2 is not None
                    and atom1 in keep_bonds_with_atoms
                    and atom2 in keep_bonds_with_atoms
                ):
                    idcs = sort_tuple((atom1, atom2))
                    if idcs in bonds:
                        assert bonds[idcs].order == bond.order, (
                            f"bond {idcs}: new bond order {bond.order} differs "
                            + f"from established bond {bonds[idcs].order}"
                        )
                    bonds[idcs] = bond
            for idcs, bond in (
                (match.posterior_bond_idcs, match.residue_definition.linking_bond),
                (match.prior_bond_idcs, match.residue_definition.linking_bond),
                (match.crosslink_idcs, match.residue_definition.crosslink),
            ):
                if idcs is not None:
                    assert bond is not None
                    idcs = sort_tuple(idcs)
                    if idcs in bonds:
                        assert bonds[idcs].order == bond.order
                    bonds[idcs] = bond

        # We should now have added every atom in the PDB file's first model
        if len(pdb_idcs) != 0:
            raise PabloError(
                f"Unidentified atoms: {pdb_idcs} (lines {', '.join(str(self.line_no[i]) for i in pdb_idcs)})",
            )

        logger.debug("Begin adding atoms to RDMol")

        # Add the atoms to the rdmol in PDB index order
        idx_pdb_to_rdmol: dict[int, int] = {}
        for i, (atom, match) in sorted(atoms.items(), key=lambda t: t[0]):
            idx_pdb_to_rdmol[i] = rdmol.add_atom_with(
                element=atom.symbol,
                formal_charge=atom.charge,
                is_aromatic=atom.aromatic,
                properties={
                    **self._generate_atom_metadata(i),
                    "_name": atom.name if use_canonical_names else self.name[i],
                    "canonical_name": atom.name,
                    "matched_residue_description": match.residue_definition.description,
                    "matched_stereo": atom.stereo or "",
                },
            )

        # rdmol indices should be in the same order as PDB indices
        assert (  # nofmt
            sorted(idx_pdb_to_rdmol.values()) == [idx_pdb_to_rdmol[k] for k in sorted(idx_pdb_to_rdmol.keys())]
        )

        logger.debug("Begin adding bonds to RDMol")

        # Add the bonds to the rdmol
        for (atom1, atom2), bond in bonds.items():
            logger.debug(f"{atom1, atom2, bond.order}")
            rdmol.add_bond(idx_pdb_to_rdmol[atom1], idx_pdb_to_rdmol[atom2], bond.order)

        logger.debug("Sanitizing...")
        # Sanitize and apply edits
        rdmol = rdmol.sanitize_and().freeze()

        logger.debug("Checking radicals")

        # Check for radicals to give more detailed error reporting
        def format_atom(atom: RdAtom) -> str:
            return (
                f"{atom.properties['chain_id']}:{atom.properties['residue_name']}"
                + f"{atom.properties['residue_number']}.{atom.name}"
                + f" ({atom.symbol}, l{atom.properties['pdb_line_no']})"
            )

        for atom in rdmol.atoms:
            if atom.n_radical_electrons != 0:
                logger.warning(
                    f"Atom {format_atom(atom)} has {atom.n_radical_electrons} radical"
                    + f" electrons, formal charge {atom.formal_charge:+}, and"
                    + f" {atom.n_bonds} bonds.",
                )
                for bond in atom.bonds:
                    atom1 = format_atom(bond.begin_atom)
                    atom2 = format_atom(bond.end_atom)
                    if atom2 == format_atom(atom):
                        atom1, atom2 = atom2, atom1
                    logger.warning(
                        f"  {atom1} bonded to {atom2} with order {bond.order}",
                    )

        logger.debug("Finished producing rdmol")
        return rdmol

    def __getitem__(self, index: int) -> dict[str, Any]:
        """
        Get a dictionary of all data fields for a specific atom index.

        Parameters
        ----------
        index
            The index of the atom to get data for
        """
        return {field.name: getattr(self, field.name)[index] for field in dataclasses.fields(self)}

    def _generate_atom_metadata(
        self,
        pdb_index: int,
    ) -> dict[str, str | int]:
        """
        Generate a metadata dict for an atom at the specified PDB index.

        The returned dictionary is used to set the atom's ``metadata``
        attribute.

        Parameters
        ----------
        pdb_index
            The PDB index of the atom
        """
        if self.res_idx is None:
            list(self.residue_indices)
            assert self.res_idx is not None, "Iterating over residue indices sets res_idx"

        return {
            "residue_name": self.res_name[pdb_index],
            "residue_number": self.res_seq[pdb_index],
            "residue_index": self.res_idx[pdb_index],
            "insertion_code": self.i_code[pdb_index],
            "chain_id": self.chain_id[pdb_index],
            "pdb_index": pdb_index,
            "atom_serial": self.serial[pdb_index],
            "b_factor": str(self.temp_factor[pdb_index]),
            "occupancy": str(self.occupancy[pdb_index]),
            "alt_loc": str(self.alt_loc[pdb_index]),
            "pdb_line_no": self.line_no[pdb_index],
            "used_synonym": self.name[pdb_index],
        }
