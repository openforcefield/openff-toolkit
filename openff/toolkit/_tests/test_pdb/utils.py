import gzip
import importlib.resources
from functools import lru_cache
from pathlib import Path

from openff.toolkit import Topology
from openff.toolkit.topology.pdb._matching import ResidueMatch
from openff.toolkit.topology.pdb._utils import unwrap
from openff.toolkit.topology.pdb.residue import AtomDefinition, ResidueDefinition


@lru_cache
def get_test_data_path(path: Path | str) -> Path:
    """Get the filename of a resource"""
    # TODO: Do this non-deprecated-ly
    assert __package__ is not None
    with importlib.resources.as_file(importlib.resources.files(__package__)) as root:
        pass
    assert root.is_dir()
    return root / "../../data/pdb_tests" / path


def load_json_topology(path: Path | str) -> Topology:
    """
    Load a ``Topology`` from a JSON file, decompressing it if it is gzipped.

    Files whose name ends in ``.gz`` are gzip-decompressed; any other file is
    read as plain UTF-8 text. This lets new test data be written as plain
    ``.topology.json`` and compressed to ``.topology.json.gz`` later without
    changing the test beyond the filename.

    Parameters
    ----------
    path
        Path to a file containing the output of ``Topology.to_json()``,
        optionally gzip-compressed. Relative paths are resolved against the
        current working directory, not the test data directory; use
        ``get_test_data_path`` to resolve those.

    Raises
    ------
    gzip.BadGzipFile
        If ``path`` ends in ``.gz`` but is not gzip-compressed.

    Notes
    -----
    Topology JSON test data should be named ``<stem>.topology.json``, where
    ``<stem>`` matches the PDB file it describes (e.g. ``1UAO.pdb`` and
    ``1UAO.topology.json``), so tests can find it with
    ``pdb_path.with_suffix(".topology.json.gz")``. To compress a file for
    committing, rename it to that form if it isn't already, then gzip it:

        git mv 1UAO.json 1UAO.topology.json  # only if misnamed
        gzip -9 -n 1UAO.topology.json

    ``gzip`` replaces ``1UAO.topology.json`` with ``1UAO.topology.json.gz``;
    stage both the removal and the new file with
    ``git add 1UAO.topology.json 1UAO.topology.json.gz``. ``-9`` gives the best
    compression, and ``-n`` omits the original file name and timestamp from the
    compressed file so that re-compressing an unchanged file produces identical
    bytes and no spurious diff. Finally, add ``.gz`` to the file name wherever
    the test refers to it.
    """
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, mode="rt", encoding="utf-8") as file:
            return Topology.from_json(file.read())
    return Topology.from_json(path.read_text(encoding="utf-8"))


def only_match(
    residue_definition: ResidueDefinition,
    index_to_atomdef: dict[int, AtomDefinition],
) -> ResidueMatch:
    """
    Return the unique successful match of ``index_to_atomdef`` to ``residue_definition``.

    Multiple or zero successful matches raises ``ValueError``.
    """
    return unwrap(
        match
        for match in ResidueMatch.create_split(residue_definition, index_to_atomdef)
        if isinstance(match, ResidueMatch)
    )
