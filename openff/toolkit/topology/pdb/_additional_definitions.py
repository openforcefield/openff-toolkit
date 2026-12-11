import itertools
import logging
import math
from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING

from openff.pablo._graph import Graph
from openff.pablo._utils import flatten, sort_tuple

from ._matching import (
    AdditionalDefMatch,
    SuccessfulMatch,
)
from .residue import AtomDefinition, BondDefinition, ResidueDefinition, _Linkages

if TYPE_CHECKING:
    from openff.pablo._pdb_data import PdbData

logger = logging.getLogger(__name__)

type PdbGraph = Graph[int, tuple[int, int], None]
type ResidueGraph = Graph[AtomDefinition, BondDefinition, _Linkages]


def apply_additional_definitions(
    data: "PdbData",
    matches: Sequence[SuccessfulMatch],
    additional_definitions: Iterable[ResidueDefinition],
) -> "list[AdditionalDefMatch]":
    """
    Get a list of additional matches that can straddle different residues

    Raises
    ======
    ValueError
        If an additional definition can be mapped to an otherwise unknown atom
        in multiple chemically distinct ways.
    AssertionError
        Asserts are used only to verify certain local invariants that cannot be
        verified statically by the type checker. Any assert error in user code
        is a bug and may indicate that results are incorrect - please report it!
    """
    logger.info("Generating graph of known info")
    pdb_graph, atoms, bonds = _get_pdb_graph(data, matches)
    logger.info(
        "  Generated graph with"
        + f" {len(atoms)} atoms"
        + f" ({sum(1 for atom in atoms.values() if atom is None)} unknown),"
        + f" {len(bonds)} bonds"
        + f" ({sum(1 for bond in bonds.values() if bond is None)} unknown)",
    )

    new_matches: list[AdditionalDefMatch] = []
    for resdef in additional_definitions:
        logger.info(f"checking {resdef.description}")
        prev_n_new_matches = len(new_matches)
        new_matches.extend(
            _map_resdef_to_graph(
                data,
                resdef,
                pdb_graph,
                atoms,
                bonds,
            ),
        )
        if prev_n_new_matches == len(new_matches):
            logger.debug("  no matches")

    # Check that all overlapping matches agree on chemistry
    matches_by_atom: defaultdict[int, list[int]] = defaultdict(list)
    for k, match in enumerate(new_matches):
        for i in match.identified_atom_idcs:
            matches_by_atom[i].append(k)
    overlapping_pairs = {
        pair
        for ks in matches_by_atom.values()
        for pair in itertools.combinations(ks, 2)
    }
    for a, b in sorted(overlapping_pairs):
        new_matches[a].check_agrees_with_where_overlaps(new_matches[b])

    return new_matches


def _get_pdb_graph(
    data: "PdbData",
    matches: Sequence[SuccessfulMatch],
) -> tuple[
    PdbGraph,
    dict[int, AtomDefinition | None],
    dict[tuple[int, int], BondDefinition | None],
]:
    """
    Compute a graph of assigned and expected chemical information
    """
    graph: PdbGraph = Graph(
        node_count_hint=len(data.name),
    )
    # Get a set of all the atom record indices - we'll filter out vsites as we go
    non_vsite_idcs: set[int] = set(range(data.n_atoms))
    # Initialize all atoms referenced by CONECT records as None (unknown chemistry)
    atoms: dict[int, AtomDefinition | None] = {
        **{i: None for i, _ in enumerate(data.conects)},
        **{i: None for i in flatten(data.conects)},
    }
    graph.add_nodes_from(atoms)
    # Initialize all bonds referenced by CONECT records as None (unknown chemistry)
    bonds: dict[tuple[int, int], BondDefinition | None] = {
        sort_tuple((i, j)): None for i, js in enumerate(data.conects) for j in js
    }
    graph.add_edges_from((i, j, (i, j)) for i, j in bonds)

    # Add chemical information from successful matches
    for match in matches:
        # Add the nodes (or at least those that haven't been added yet)
        graph.add_nodes_from(match.res_atom_idcs, skip_existing=True)
        # Update atomic chemical info
        atoms.update(match.index_to_atomdef.items())
        # Remove virtual sites from the list of atom idcs we'll add later
        for i in match.vsite_idcs:
            assert i not in atoms, (
                "Conect records to virtual sites should have already been filtered out"
            )
            non_vsite_idcs.remove(i)
        # Update bond chemical info
        new_bonds = match.get_sorted_bond_map()
        for (i, j), bond in new_bonds.items():
            assert i < j, f"{i} >= {j}"
            if (i, j) in bonds and bonds[(i, j)] is not None:
                assert bonds[i, j] == bond, (
                    f"incompatible matches: {(i, j)=}: {bonds[i, j]=} != {bond}"
                )
            graph.add_nodes_from([i, j], skip_existing=True)
            graph.add_edge(i, j, (i, j), tolerate_existing=True)
            bonds[i, j] = bond

    # Add any remaining atoms that were not virtual sites (eg, those not
    # referenced in matches or conect records)
    graph.add_nodes_from(non_vsite_idcs, skip_existing=True)

    return (graph, atoms, bonds)


def _prettify_mapping(data: "PdbData", new_mapping: "AdditionalDefMatch") -> str:
    pad = math.ceil(math.log10(max(len(data.line_no), *data.line_no)))
    return ", ".join(
        f"\n      {data.name[k]:>5} (idx{k:0>{pad}}@l{data.line_no[k]:0>{pad}}): <{v.symbol}{v.name!r}{' (leaving)' if v.leaving else ''}>"
        for k, v in sorted(new_mapping.index_to_atomdef.items())
    )


def _map_resdef_to_graph(
    data: "PdbData",
    resdef: ResidueDefinition,
    pdb_graph: PdbGraph,
    atoms: dict[int, AtomDefinition | None],
    bonds: dict[tuple[int, int], BondDefinition | None],
) -> "list[AdditionalDefMatch]":
    """Find all ways to match this additional residue definition to the graph

    Raises
    ======
    AmbiguousMatchError
        If the residue definition can be mapped to an otherwise unknown atom or
        bond in multiple chemically distinct ways.
    """

    # Mappings can only agree if they identify the same atoms
    mappings_by_atoms: defaultdict[frozenset[int], list[AdditionalDefMatch]] = (
        defaultdict(list)
    )
    resdef_graphs = list(resdef._to_graphs())
    logger.debug(
        f"  {resdef.description} has {len(resdef_graphs)} graphs,"
        + f" {resdef.n_expected_atoms} expected atoms,"
        + f" {resdef.n_core_atoms} core atoms.",
    )
    n_successful_mappings = 0
    for i, resdef_graph in enumerate(resdef_graphs):
        logger.debug(f"  Finding mappings for graph {i}")
        linkages = resdef_graph.attrs
        for mapping in _get_all_mappings(data, pdb_graph, resdef_graph, atoms, bonds):
            n_successful_mappings += 1
            new_mapping = AdditionalDefMatch.from_mapping(
                mapping,
                resdef,
                linkages,
            )
            # Discard the new mapping if it would assign the same chemistry as
            # an existing mapping
            if any(
                mapping.agrees_with(new_mapping)
                for mapping in mappings_by_atoms[new_mapping.identified_atom_idcs]
            ):
                continue

            mapping_readable = _prettify_mapping(data, new_mapping)
            logger.debug(f"    Found a new mapping: {mapping_readable}")
            mappings_by_atoms[new_mapping.identified_atom_idcs].append(new_mapping)

    mappings = list(flatten(mappings_by_atoms.values()))
    logger.info(
        f"  Found {len(mappings)} unique mappings to {resdef.description} from"
        + f" {n_successful_mappings} total mappings",
    )
    # for mapping in mappings:
    #     logger.info(f"    {_prettify_mapping(data, mapping)}")

    return mappings


def _get_all_mappings(
    data: "PdbData",
    pdb_graph: PdbGraph,
    resdef_graph: ResidueGraph,
    atoms: dict[int, AtomDefinition | None],
    bonds: dict[tuple[int, int], BondDefinition | None],
) -> Iterator[Mapping[int, AtomDefinition]]:
    def node_matcher(
        pdb_idx_and_desymm: tuple[int, int],
        new_atomdef_and_desymm: tuple[AtomDefinition, int],
    ) -> bool:
        pdb_idx, desymm_a = pdb_idx_and_desymm
        new_atomdef, desymm_b = new_atomdef_and_desymm

        old_atomdef = atoms[pdb_idx]
        # If the new atom is a non-matching atom, then it matches any node
        if new_atomdef.symbol == "":
            return True
        # Desymmetrize hydrogens
        if (
            new_atomdef.symbol == "H"
            and data.element[pdb_idx].upper() == "H"
            and desymm_a != desymm_b
        ):
            return False
        # If this atom is unidentified, check the element matches the PDB file
        if old_atomdef is None:
            return new_atomdef.symbol.upper() == data.element[pdb_idx].upper()
        # Otherwise, check that the chemical information matches
        # between PDB file, old chem info, and new chem info
        return (  # nofmt
            data.element[pdb_idx].upper() == new_atomdef.symbol.upper()
            and old_atomdef.symbol == new_atomdef.symbol
            and old_atomdef.charge == new_atomdef.charge
        )

    def edge_matcher(
        pdb_idcs: tuple[int, int],
        new_bonddef: BondDefinition,
    ) -> bool:
        old_bonddef = bonds[pdb_idcs]
        # If this bond is unidentified, accept the new chemical information
        if old_bonddef is None:
            return True
        # Otherwise, accept this match if both assign the same chemical information
        return old_bonddef.order == new_bonddef.order

    n_resdef_neighbours_map = {
        resdef_atom: sum(1 for _ in resdef_graph.neighbours(resdef_atom))
        for resdef_atom in resdef_graph.nodes
    }
    n_pdb_neighbours_map = {
        pdb_idx: sum(1 for _ in pdb_graph.neighbours(pdb_idx))
        for pdb_idx in pdb_graph.nodes
    }

    pdb_graph_desymm = pdb_graph.desymmetrize_leaf_nodes(
        key=lambda pdb_idx: data.element[pdb_idx].upper(),
    )
    resdef_desymm = resdef_graph.desymmetrize_leaf_nodes(
        key=lambda atom: atom.symbol,
    )

    for desymm_mapping in pdb_graph_desymm.get_mappings(
        resdef_desymm,
        node_matcher=node_matcher,
        edge_matcher=edge_matcher,
        subgraph=True,
        induced=True,
    ):
        mapping = {k: v for (k, _), (v, _) in desymm_mapping.items()}
        if (
            _has_valid_connectivity(
                data,
                mapping,
                n_pdb_neighbours_map,
                n_resdef_neighbours_map,
            )
            # Also require that this mapping would cover an unknown atom
            # TODO: Allow covering an unknown bond as well
            and any(atoms[i] is None for i in mapping)
        ):
            yield mapping


def _has_valid_connectivity(
    data: "PdbData",
    mapping: dict[int, AtomDefinition],
    n_pdb_neighbours_map: dict[int, int],
    n_resdef_neighbours_map: dict[AtomDefinition, int],
) -> bool:
    """
    True if ``mapping`` could be valid chemical information for ``pdb_graph``.

    "Valid" means all of the following must be true:

    1. Any atom whose elemental symbol in ``resdef_graph`` is not the empty
    string has the same number of neighbours in both graphs
    2. Any atom whose elemental symbol in ``resdef_graph`` is not the empty
    string has a name in the PDB file that is either the canonical name of the
    atom definition or one of its synonyms.
    3. All atoms have the same number of neighbours in the PDB graph as the
    residue definition

    """
    for pdb_idx, resdef_atom in mapping.items():
        if resdef_atom.symbol == "":
            continue

        if resdef_atom.symbol == "":
            if data.name[pdb_idx] not in resdef_atom.names:
                logger.debug(
                    f"    MAPPING INVALID: invalid name {data.name[pdb_idx]} in PDB for {resdef_atom}",
                )
                return False
            continue

        n_resdef_neighbours = n_resdef_neighbours_map[resdef_atom]
        n_pdb_neighbours = n_pdb_neighbours_map[pdb_idx]
        if n_resdef_neighbours != n_pdb_neighbours:
            logger.debug(
                f"    MAPPING INVALID: {n_pdb_neighbours=} but {n_resdef_neighbours=} for {resdef_atom}",
            )
            return False

    return True
