from collections.abc import Callable, Hashable, Iterable, Iterator, Mapping
from pprint import pformat
from typing import Literal, overload

import rustworkx as rx

from openff.toolkit.topology.pdb._utils import unwrap
from openff.toolkit.topology.pdb.exceptions import PabloError

__all__ = ["Graph"]


class _NoEdgeSentinel:
    pass


class Graph[NodeT: Hashable, EdgeT: Hashable, AttrT]:
    @overload
    def __init__(
        self,
        *,
        attrs: AttrT,
        node_count_hint: int | None = None,
        edge_count_hint: int | None = None,
    ): ...
    @overload
    def __init__(
        self,
        *,
        node_count_hint: int | None = None,
        edge_count_hint: int | None = None,
    ): ...
    def __init__(
        self,
        *,
        attrs: AttrT = None,  # type: ignore[assignment]  # overloads guarantee AttrT is None here
        node_count_hint: int | None = None,
        edge_count_hint: int | None = None,
    ):
        self._graph: rx.PyGraph[NodeT, EdgeT] = rx.PyGraph(
            multigraph=False,
            node_count_hint=node_count_hint,
            edge_count_hint=edge_count_hint,
        )
        self._node_idcs: dict[NodeT, int] = {}
        self._edge_idcs: dict[EdgeT, int] = {}
        # Read only via property so that AttrT is covariant
        self._attrs: AttrT = attrs
        super().__init__()

    def __contains__(self, item: NodeT | EdgeT):
        return item in self._node_idcs or item in self._edge_idcs

    def __repr__(self) -> str:
        idcs_to_nodes = {v: k for k, v in self._node_idcs.items()}
        idcs_to_edges = {v: k for k, v in self._edge_idcs.items()}
        node_idcs_to_edges = {
            (node_idx_a, node_idx_b): idcs_to_edges[edge_idx]
            for (
                edge_idx,
                (node_idx_a, node_idx_b, _weight),
            ) in self._graph.edge_index_map().items()
        }
        return (
            f"<{self.__class__.__name__} object with nodes {pformat(idcs_to_nodes)} "
            + f"and edges {pformat(node_idcs_to_edges)}>"
        )

    @property
    def attrs(self) -> AttrT:
        """Data describing the graph as a whole"""
        return self._attrs

    @property
    def n_nodes(self) -> int:
        return self._graph.num_nodes()

    @property
    def n_edges(self) -> int:
        return self._graph.num_edges()

    @property
    def nodes(self) -> Iterator[NodeT]:
        yield from self._node_idcs.keys()

    @property
    def edges(self) -> Iterator[EdgeT]:
        yield from self._edge_idcs.keys()

    def neighbours(self, node: NodeT) -> Iterator[NodeT]:
        node_idx = self._node_idcs[node]
        neighbour_idcs = self._graph.neighbors(node_idx)
        for neighbour_idx in neighbour_idcs:
            yield self._graph.get_node_data(neighbour_idx)

    def _add_edge_between_indices(
        self,
        node_a_idx: int,
        node_b_idx: int,
        edge: EdgeT,
        *,
        tolerate_existing: bool = False,
    ):
        try:
            existing_edge = self._graph.get_edge_data(node_a_idx, node_b_idx)
        except rx.NoEdgeBetweenNodes:
            existing_edge = _NoEdgeSentinel()
        if edge in self._edge_idcs:
            if tolerate_existing and existing_edge == edge:
                return
            raise PabloError(f"Cannot add existing edge {edge!r}")
        self._edge_idcs[edge] = self._graph.add_edge(node_a_idx, node_b_idx, edge)
        if not isinstance(existing_edge, _NoEdgeSentinel):
            del self._edge_idcs[existing_edge]

    def add_edge(
        self,
        node_a: NodeT,
        node_b: NodeT,
        edge: EdgeT,
        *,
        tolerate_existing: bool = False,
    ):
        node_a_idx = self._node_idcs[node_a]
        node_b_idx = self._node_idcs[node_b]
        self._add_edge_between_indices(
            node_a_idx,
            node_b_idx,
            edge,
            tolerate_existing=tolerate_existing,
        )

    def add_edges_from(
        self,
        obj_list: Iterable[tuple[NodeT, NodeT, EdgeT]],
        *,
        tolerate_existing: bool = False,
    ):
        for params in obj_list:
            self.add_edge(*params, tolerate_existing=tolerate_existing)

    def add_node(self, node: NodeT, *, skip_existing: bool = False):
        if node in self._node_idcs:
            if skip_existing:
                return
            raise PabloError("Cannot add existing node")
        self._node_idcs[node] = self._graph.add_node(node)

    def add_nodes_from(self, nodes: Iterable[NodeT], *, skip_existing: bool = False):
        for node in nodes:
            self.add_node(node, skip_existing=skip_existing)

    def is_isomorphic_to[OtherNodeT: Hashable, OtherEdgeT: Hashable, OtherAttrT](
        self,
        other: "Graph[OtherNodeT, OtherEdgeT, OtherAttrT]",
        node_matcher: Callable[[NodeT, OtherNodeT], bool] | None = None,
        edge_matcher: Callable[[EdgeT, OtherEdgeT], bool] | None = None,
        id_order: bool = True,
        call_limit: int | None = None,
    ) -> bool:
        iterator = _vf2_mapping(
            first=self._graph,
            second=other._graph,
            node_matcher=node_matcher,
            edge_matcher=edge_matcher,
            id_order=id_order,
            call_limit=call_limit,
        )
        try:
            next(iterator)
        except StopIteration:
            return False
        else:
            return True

    def is_subgraph_of[OtherNodeT: Hashable, OtherEdgeT: Hashable, OtherAttrT](
        self,
        other: "Graph[OtherNodeT, OtherEdgeT, OtherAttrT]",
        node_matcher: Callable[[NodeT, OtherNodeT], bool] | None = None,
        edge_matcher: Callable[[EdgeT, OtherEdgeT], bool] | None = None,
        id_order: bool = True,
        call_limit: int | None = None,
    ) -> bool:
        iterator = _vf2_mapping(
            first=other._graph,
            second=self._graph,
            node_matcher=(None if node_matcher is None else lambda x, y: node_matcher(y, x)),
            edge_matcher=(None if edge_matcher is None else lambda x, y: edge_matcher(y, x)),
            id_order=id_order,
            call_limit=call_limit,
            subgraph=True,
            induced=True,
        )
        try:
            next(iterator)
        except StopIteration:
            return False
        else:
            return True

    def get_mappings[OtherNodeT: Hashable, OtherEdgeT: Hashable, OtherAttrT](
        self,
        other: "Graph[OtherNodeT, OtherEdgeT, OtherAttrT]",
        node_matcher: Callable[[NodeT, OtherNodeT], bool] | None = None,
        edge_matcher: Callable[[EdgeT, OtherEdgeT], bool] | None = None,
        id_order: bool = True,
        subgraph: bool = False,
        induced: bool = True,
        call_limit: int | None = None,
    ) -> Iterator[dict[NodeT, OtherNodeT]]:
        nodes = {v: k for k, v in self._node_idcs.items()}
        other_nodes = {v: k for k, v in other._node_idcs.items()}
        for mapping in _vf2_mapping(
            first=self._graph,
            second=other._graph,
            node_matcher=node_matcher,
            edge_matcher=edge_matcher,
            id_order=id_order,
            subgraph=subgraph,
            induced=induced,
            call_limit=call_limit,
        ):
            yield {nodes[i]: other_nodes[j] for i, j in mapping.items()}

    def is_connected(self) -> bool:
        return rx.is_connected(self._graph)

    def desymmetrize_leaf_nodes[KeyT: Hashable](
        self,
        key: Callable[[NodeT], KeyT] = lambda n: n,  # type: ignore[assignment, return-value]  # KeyT is NodeT when key is omitted
    ) -> "Graph[tuple[NodeT, int], EdgeT, AttrT]":
        """
        Append an integer to desymmetrize leaf nodes

        Sibling leaf nodes with the same ``key`` are desymmetrized by placing
        them in a tuple with increasing integers. Nodes that are not leafs or
        are already asymmetric are given the integer 0. The default value of
        ``key`` uses the entire node value as the key.
        """
        new_graph = Graph[tuple[NodeT, int], EdgeT, AttrT](attrs=self.attrs)

        old_to_new: dict[int, int] = {}
        leaf_nodes: dict[tuple[int, KeyT], list[int]] = {}
        for node_idx in self._graph.node_indices():
            n_edges = self._graph.degree(node_idx)
            if n_edges != 1:
                node = (self._graph[node_idx], 0)
                new_graph.add_node(node)
                old_to_new[node_idx] = new_graph._node_idcs[node]
                continue
            # node_idx is a leaf node
            parent = unwrap(self._graph.neighbors(node_idx))
            node_key = key(self._graph[node_idx])
            leaf_nodes.setdefault((parent, node_key), []).append(node_idx)

        for symm_sibling_leaf_nodes in leaf_nodes.values():
            for i, node_idx in enumerate(symm_sibling_leaf_nodes):
                node = (self._graph[node_idx], i)
                new_graph.add_node(node)
                old_to_new[node_idx] = new_graph._node_idcs[node]

        for (
            old_node_a_idx,
            old_node_b_idx,
            edge,
        ) in self._graph.edge_index_map().values():
            node_a_idx = old_to_new[old_node_a_idx]
            node_b_idx = old_to_new[old_node_b_idx]
            new_graph._add_edge_between_indices(node_a_idx, node_b_idx, edge)

        return new_graph


def _vf2_mapping[
    NodeT: Hashable,
    EdgeT: Hashable,
    OtherNodeT: Hashable,
    OtherEdgeT: Hashable,
](
    first: rx.PyGraph[NodeT, EdgeT],
    second: rx.PyGraph[OtherNodeT, OtherEdgeT],
    node_matcher: Callable[[NodeT, OtherNodeT], bool] | None = None,
    edge_matcher: Callable[[EdgeT, OtherEdgeT], bool] | None = None,
    id_order: bool = True,
    subgraph: bool = False,
    induced: bool = True,
    call_limit: int | None = None,
) -> Iterator[Mapping[int, int]]:
    first_labeled: rx.PyGraph[
        tuple[Literal["FIRST", "SECOND"], NodeT | OtherNodeT],
        tuple[Literal["FIRST", "SECOND"], EdgeT | OtherEdgeT],
    ] = rx.PyGraph()
    first_comp_dict = first_labeled.compose(
        # compose type annotation is too restrictive
        first,  # type: ignore[arg-type] # pyright: ignore[reportArgumentType]
        {},
        node_map_func=lambda x: ("FIRST", x),  # type: ignore[arg-type,return-value] # pyright: ignore[reportArgumentType]
        edge_map_func=lambda x: ("FIRST", x),  # type: ignore[arg-type,return-value] # pyright: ignore[reportArgumentType]
    )
    assert first_comp_dict == {i: i for i in range(first.num_nodes())}
    second_labeled: rx.PyGraph[
        tuple[Literal["FIRST", "SECOND"], NodeT | OtherNodeT],
        tuple[Literal["FIRST", "SECOND"], EdgeT | OtherEdgeT],
    ] = rx.PyGraph()
    second_comp_dict = second_labeled.compose(
        # compose type annotation is too restrictive
        second,  # type: ignore[arg-type]# pyright: ignore[reportArgumentType]
        {},
        node_map_func=lambda x: ("SECOND", x),  # type: ignore[arg-type,return-value] # pyright: ignore[reportArgumentType]
        edge_map_func=lambda x: ("SECOND", x),  # type: ignore[arg-type,return-value] # pyright: ignore[reportArgumentType]
    )
    assert second_comp_dict == {i: i for i in range(second.num_nodes())}
    return rx.vf2_mapping(
        first_labeled,
        second_labeled,
        node_matcher=(
            None
            if node_matcher is None
            else lambda a, b: (
                node_matcher(a[1], b[1])  # pyright: ignore[reportArgumentType]
                if a[0] == "FIRST"
                else node_matcher(b[1], a[1])  # pyright: ignore[reportArgumentType]
            )
        ),
        edge_matcher=(
            None
            if edge_matcher is None
            else lambda a, b: (
                edge_matcher(a[1], b[1])  # pyright: ignore[reportArgumentType]
                if a[0] == "FIRST"
                else edge_matcher(b[1], a[1])  # pyright: ignore[reportArgumentType]
            )
        ),
        id_order=id_order,
        subgraph=subgraph,
        induced=induced,
        call_limit=call_limit,
    )
