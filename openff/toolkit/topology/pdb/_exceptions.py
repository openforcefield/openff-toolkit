"""
Exceptions for the PDB loader.

This is a private module for internal use. It re-exports the exceptions in
:py:module:`openff.pablo.exceptions`, and also provides creation functions for
exceptions that can be consumed publically but are produced privately.
"""

__all__ = [
    "PabloError",
    "ResidueValidationError",
    "PdbResidueMatchError",
    "UnknownOrAmbiguousSerialInConectError",
    "MissingAtomError",
    "create_pdb_residue_match_error",
]


import dataclasses
import itertools
from collections.abc import Collection, Iterable, Mapping, Sequence
from typing import TYPE_CHECKING

from openff.pablo._matching import (
    MatchProtocol,
    MismatchProtocol,
    NoResidueDefinitions,
    ResidueMatch,
    ResidueMismatch,
    SuccessfulMatch,
)
from openff.pablo._utils import flatten, unwrap
from openff.pablo.ccd._ccdcache import CcdCache
from openff.pablo.exceptions import (
    MissingAtomError,
    PabloError,
    PdbResidueMatchError,
    ResidueValidationError,
    UnknownOrAmbiguousSerialInConectError,
)
from openff.pablo.residue import ResidueDefinition, _Linkages

if TYPE_CHECKING:
    from openff.pablo._pdb_data import PdbData


def _format_linenos(data: "PdbData", res_atom_idcs: Sequence[int]) -> str:
    line_nos = sorted(
        [data.line_no[j] for j in res_atom_idcs if data.line_no[j] != -1],
    )
    if len(line_nos) == 0:
        return "l?"
    first, last = line_nos[0], line_nos[-1]
    if line_nos == list(range(first, last + 1)):
        return f"l{first}-{last}"
    else:
        return f"l{first}"


def _collapse_mismatches[T: MismatchProtocol | SuccessfulMatch](
    residue_errors: Sequence[T],
) -> list[T]:
    """
    Merge mismatches that differ only in the linkages they reject.

    Mismatches of the same type, residue definition and reason are replaced by
    the first of them, carrying the linkages of all of them. Order is otherwise
    preserved.
    """
    collapsed: list[T] = []
    mismatch_positions: dict[tuple[type, ResidueDefinition, str], int] = {}
    for err in residue_errors:
        if not isinstance(err, ResidueMismatch):
            collapsed.append(err)
            continue
        key = (type(err), err.residue_definition, err.reason)
        if key not in mismatch_positions:
            mismatch_positions[key] = len(collapsed)
            collapsed.append(err)
            continue
        position = mismatch_positions[key]
        earlier = collapsed[position]
        assert isinstance(earlier, ResidueMismatch)
        collapsed[position] = dataclasses.replace(
            earlier,
            linkages=earlier.linkages | err.linkages,
        )
    return collapsed


def _other_linkages(
    err: ResidueMismatch,
    residue_errors: Sequence[MismatchProtocol | SuccessfulMatch],
) -> list[frozenset[_Linkages]]:
    """The linkages of the other mismatches to ``err``'s residue definition"""
    return [
        other.linkages
        for other in residue_errors
        if other is not err
        and isinstance(other, ResidueMismatch)
        and other.residue_definition == err.residue_definition
    ]


def _is_all_other_linkages(
    err: ResidueMismatch,
    residue_errors: Sequence[MismatchProtocol | SuccessfulMatch],
) -> bool:
    """
    Whether ``err`` rejects every linkage the definition's other mismatches don't.

    True only if every other mismatch to the same residue definition rejects a
    single linkage, ``err`` rejects several, and together they reject every
    linkage of the definition exactly once.
    """
    other_linkages = _other_linkages(err, residue_errors)
    if len(err.linkages) < 2 or len(other_linkages) == 0:
        return False
    singles = frozenset(flatten(other_linkages))
    return (
        all(len(other) == 1 for other in other_linkages)
        and len(singles) == len(other_linkages)
        and singles.isdisjoint(err.linkages)
        and singles | err.linkages
        == frozenset(err.residue_definition._linkage_combinations)
    )


def _order_all_other_linkages_last[T: MismatchProtocol | SuccessfulMatch](
    residue_errors: Sequence[T],
) -> list[T]:
    """
    Move each "all other linkages" mismatch after its definition's other mismatches.
    """
    ordered = list(residue_errors)
    for err in residue_errors:
        if not (
            isinstance(err, ResidueMismatch)
            and _is_all_other_linkages(err, residue_errors)
        ):
            continue
        ordered.pop(next(i for i, other in enumerate(ordered) if other is err))
        last_other = max(
            i
            for i, other in enumerate(ordered)
            if isinstance(other, ResidueMismatch)
            and other.residue_definition == err.residue_definition
        )
        ordered.insert(last_other + 1, err)
    return ordered


def _report_linkages(
    residue_definition: ResidueDefinition,
    linkages: frozenset[_Linkages],
    all_other_linkages: bool,
) -> tuple[str, str, bool]:
    """
    The aligned column and the trailing text describing ``linkages``, and
    whether either uses bond symbols

    A single linkage is shown in the column, and several are shown as ``***``.
    Several linkages are also listed after the reason, unless they are every
    linkage of the definition or, if ``all_other_linkages`` is true, all the
    linkages that the definition's other mismatches don't reject.
    """
    if len(linkages) == 0:
        return "   ", "", False
    if len(linkages) == 1:
        return unwrap(linkages).report(), "", True
    if all_other_linkages or linkages == frozenset(
        residue_definition._linkage_combinations,
    ):
        return "***", "", False
    reports = [
        combination.report()
        for combination in residue_definition._linkage_combinations
        if combination in linkages
    ]
    return "***", f" ({', '.join(reports)})", True


@dataclasses.dataclass(frozen=True)
class _ReportBlock:
    """Report lines shared by one or more residue definitions"""

    descriptions: tuple[str, ...]
    """Descriptions of the residue definitions, in order of first appearance"""
    lines: tuple[str, ...]
    """One line per mismatch: the linkage column, if shown, then why it didn't match"""
    uses_bond_symbols: bool
    """Whether any of the lines show bond symbols"""


def _mismatch_blocks(
    residue_errors: Sequence[MismatchProtocol | SuccessfulMatch],
) -> list[_ReportBlock]:
    """
    Group a residue's mismatches by residue definition and fold identical groups.

    Definitions keep the order of their first mismatch, and a definition's
    mismatches keep their order within it. Definitions whose lines are
    identical share a single block. The linkage column is only shown if some
    line of the residue's report uses bond symbols.
    """
    by_definition: dict[ResidueDefinition, list[tuple[str, str, bool, str]]] = {}
    for err in residue_errors:
        if isinstance(err, ResidueMismatch):
            column, listed_linkages, uses_symbols = _report_linkages(
                err.residue_definition,
                err.linkages,
                _is_all_other_linkages(err, residue_errors),
            )
            by_definition.setdefault(err.residue_definition, []).append(
                (column, listed_linkages, uses_symbols, err.reason),
            )
    shows_column = any(
        uses_symbols
        for reports in by_definition.values()
        for _, _, uses_symbols, _ in reports
    )

    blocks: list[_ReportBlock] = []
    block_positions: dict[tuple[str, ...], int] = {}
    for resdef, reports in by_definition.items():
        lines = [
            f"{column + ' ' if shows_column else ''}didn't match:"
            + f" {reason}{listed_linkages}"
            for column, listed_linkages, _, reason in reports
        ]
        uses_bond_symbols = any(uses_symbols for _, _, uses_symbols, _ in reports)
        key = tuple(lines)
        if key in block_positions:
            position = block_positions[key]
            blocks[position] = dataclasses.replace(
                blocks[position],
                descriptions=(*blocks[position].descriptions, resdef.description),
            )
        else:
            block_positions[key] = len(blocks)
            blocks.append(
                _ReportBlock(
                    descriptions=(resdef.description,),
                    lines=key,
                    uses_bond_symbols=uses_bond_symbols,
                ),
            )
    return blocks


def _description_width(descriptions: Sequence[str]) -> int:
    """Width of the description column, ignoring a single unusually long one"""
    lengths = sorted(len(description) for description in descriptions)
    if len(lengths) > 2 and lengths[-1] - lengths[-2] > 30:
        return lengths[-2]
    return lengths[-1] if len(lengths) > 0 else 0


def _format_mismatch_blocks(blocks: Sequence[_ReportBlock]) -> list[str]:
    """
    Report lines for a residue's mismatches, drawn as a tree.

    A block for a single definition starts with its description, with its lines
    aligned in a column after it. A block shared by several definitions lists
    their descriptions on a line of their own, followed by its lines in the
    same column. Shared descriptions don't affect the column's width.
    """
    width = _description_width(
        [block.descriptions[0] for block in blocks if len(block.descriptions) == 1],
    )
    lines: list[str] = []
    for i, block in enumerate(blocks):
        is_last = i == len(blocks) - 1
        branch = "╰─" if is_last else "├─"
        stem = " " if is_last else "│"
        if len(block.descriptions) > 1:
            lines.append(f"    {branch} {', '.join(block.descriptions)}")
            lines.extend(f"    {stem}  {' ' * width} {line}" for line in block.lines)
        else:
            description = unwrap(block.descriptions)
            padded = description.ljust(width)
            first, *rest = block.lines
            lines.append(f"    {branch} {padded} {first}")
            lines.extend(f"    {stem}  {' ' * len(padded)} {line}" for line in rest)
    return lines


def create_pdb_residue_match_error(
    data: "PdbData",
    errors: list[list[MismatchProtocol] | list[SuccessfulMatch]],
    residue_library: Mapping[str, Collection[ResidueDefinition]],
    additional_definitions: Sequence[ResidueDefinition] = (),
    additional_matches: Sequence[SuccessfulMatch] | None = None,
    unmatched_pdb_idcs: Iterable[int] = (),
    unmatched_pdb_conects: Iterable[tuple[int, int]] = (),
) -> PdbResidueMatchError:
    msg: list[str] = [
        "some residues could not be identified",
        "A topology cannot be created without chemical information for every",
        (
            f"atom and bond. The following residues present in PDB file\n{data.src_filename}"
            if data.src_filename is not None
            else "atom and bond. The following residues present in the PDB file"
        ),
        "could not be identified from the provided residue library:",
    ]
    missing_resnames: set[str] = set()
    shows_bond_symbols = False
    residue_msg: list[str] = []

    for residue_errors in errors:
        if len(residue_errors) == 0:
            continue

        prototype_residue_error = residue_errors[0]
        i = prototype_residue_error.prototype_index
        src = _format_linenos(data, prototype_residue_error.res_atom_idcs)
        resid = f"{data.chain_id[i]}:{data.res_name[i]}#{data.res_seq[i]}"

        if isinstance(prototype_residue_error, MismatchProtocol):
            missing_resnames.add(data.res_name[i])

        residue_mismatch_resdef_description_lens = sorted(
            [
                len(match.residue_definition.description)
                for match in residue_errors
                if isinstance(match.residue_definition, ResidueDefinition)
            ],
        )
        max_padding = 0
        if len(residue_mismatch_resdef_description_lens) > 2 and (
            residue_mismatch_resdef_description_lens[-1]
            - residue_mismatch_resdef_description_lens[-2]
            > 30
        ):
            max_padding = residue_mismatch_resdef_description_lens[-2]
        elif len(residue_mismatch_resdef_description_lens) > 0:
            max_padding = residue_mismatch_resdef_description_lens[-1]

        if isinstance(prototype_residue_error, MatchProtocol):
            residue_msg.append(
                f"  {resid} ({src}): Multiple conflicting residue definition matches:",
            )
        elif (
            isinstance(prototype_residue_error, NoResidueDefinitions)
            and len(residue_errors) == 1
        ):
            residue_msg.append(f"  {resid} ({src}): No residue definitions")
        else:
            residue_msg.append(f"  {resid} ({src}): No matching residue definitions:")

        collapsed_errors = _order_all_other_linkages_last(
            _collapse_mismatches(sorted(residue_errors, key=lambda x: str(type(x)))),
        )
        blocks = _mismatch_blocks(collapsed_errors)
        residue_msg.extend(_format_mismatch_blocks(blocks))
        shows_bond_symbols |= any(block.uses_bond_symbols for block in blocks)
        for err in collapsed_errors:
            if isinstance(err, NoResidueDefinitions | ResidueMismatch):
                continue
            elif isinstance(err, ResidueMatch):
                desc = err.residue_definition.description
                padding = max(0, max_padding - len(desc))
                residue_msg.append(
                    f"    ├─ {desc}{' ' * padding} {err.linkages.report()}"
                )
                shows_bond_symbols = True
            else:
                residue_msg.append(f"    ├ {err.description}")

        if residue_msg[-1].startswith("    ├"):
            residue_msg[-1] = "    ╰" + residue_msg[-1][5:]

        residue_msg.append("")

    if residue_msg[-1:] == [""]:
        residue_msg = residue_msg[:-1]

    if shows_bond_symbols:
        msg.extend(
            [
                "Key: ← link to previous residue, × crosslink, → link to next residue,"
                + " · not formed, *** several combinations",
                "",
            ],
        )
    msg.extend(residue_msg)

    def format_atom(i: int) -> str:
        return f"{data.chain_id[i]}:{data.res_name[i]}{data.res_seq[i]}.{data.name[i]} (l{data.line_no[i]})"

    unmatched_pdb_idcs = set(unmatched_pdb_idcs)
    unmatched_atoms = [format_atom(i) for i in unmatched_pdb_idcs]
    unmatched_bonds = [
        f"{format_atom(i)} CONECTed to {format_atom(j)}"
        for i, j in unmatched_pdb_conects
        if i not in unmatched_pdb_idcs and j not in unmatched_pdb_idcs
    ]
    if len(additional_definitions) > 0:
        if additional_matches is None:
            msg.extend(
                [
                    "",
                    "additional_definitions were not consulted because they",
                    "cannot resolve the above ambiguity.",
                ],
            )
        elif len(additional_matches) == 0:
            msg.extend(
                [
                    "",
                    "Also, no graph-based matches could be found amongst",
                    "the additional_definitions",
                ],
            )
        else:
            msg.extend(
                [
                    "",
                    "Also, the following additional_definitions could be",
                    "matched to unknown atoms and bonds, but they did not cover",
                    "all atoms and bonds that were unknown after initial",
                    "matching and so some atoms or bonds were left without",
                    "chemical information:",
                ],
            )
            match_resdef_counts: dict[ResidueDefinition, int] = {}
            for match in additional_matches:
                match_resdef_counts.setdefault(match.residue_definition, 0)
                match_resdef_counts[match.residue_definition] += 1
            for match, count in match_resdef_counts.items():
                msg.append(
                    f"  {match.description}{'' if count == 1 else ' (matched ' + str(count) + ' times)'}",
                )

            max_print_unmatched_lines = 10
            if len(unmatched_atoms) == 0:
                msg.append("All atoms were identified.")
            else:
                atom_len = max(len(s) for s in unmatched_atoms)
                batch_size = (80) // (atom_len + 2)
                snipped_atoms = (
                    len(unmatched_atoms) - max_print_unmatched_lines * batch_size
                )
                msg.extend(
                    [
                        "The following atoms were left unidentified:",
                        *(
                            "  "
                            + "  ".join(
                                f"{{:<{atom_len}}}".format(
                                    atom.replace(
                                        " ",
                                        " " * (atom_len - len(atom) + 1),
                                    ),
                                )
                                for atom in atoms
                            )
                            for atoms in itertools.islice(
                                itertools.batched(
                                    unmatched_atoms,
                                    batch_size,
                                ),
                                max_print_unmatched_lines,
                            )
                        ),
                        *(
                            (f"  ... and {snipped_atoms} more.",)
                            if snipped_atoms > 0
                            else ()
                        ),
                    ],
                )

            if len(unmatched_bonds) == 0:
                msg.append("All bonds between known atoms were identified")
            else:
                snipped_bonds = len(unmatched_bonds) - max_print_unmatched_lines
                msg.extend(
                    [
                        "The following bonds between known atoms were left unidentified:",
                        *(
                            "  " + line
                            for line in itertools.islice(
                                unmatched_bonds,
                                max_print_unmatched_lines,
                            )
                        ),
                        *(
                            (f"  ... and {snipped_bonds} more.",)
                            if snipped_bonds > 0
                            else ()
                        ),
                    ],
                )

    if (
        any(
            len(resname) <= 3 and resname not in ("UNK", "UNL")
            for resname in missing_resnames
        )
        and isinstance(residue_library, CcdCache)
        and not residue_library.auto_download
    ):
        msg.extend(
            [
                "",
                "Some missing residues are likely to be in the CCD; if the CCD",
                "form is what you intend, you can download them automatically",
                "by setting `residue_library.auto_download = True` or manually",
                "with the get_from_ccd method.",
            ],
        )

    return PdbResidueMatchError("\n".join(msg))
