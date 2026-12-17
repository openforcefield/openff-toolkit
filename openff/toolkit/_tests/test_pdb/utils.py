import gzip
import importlib.resources
import math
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


def pdb_atom_line(
    serial: int,
    name: str,
    res_name: str,
    res_seq: int | str,
    xyz: tuple[float, float, float],
    element: str = "",
    chain_id: str = "A",
    record: str = "ATOM",
) -> str:
    """
    Format a single ``ATOM`` or ``HETATM`` line in fixed PDB columns.

    Names shorter than four characters are indented by one column, as is
    conventional for single-letter elements. ``element`` may be ``""`` to
    leave the element column blank.
    """
    padded_name = f" {name:<3}" if len(name) < 4 else name
    x, y, z = xyz
    return (
        f"{record:<6}{serial:>5} {padded_name} {res_name:>3} {chain_id}{res_seq!s:>4}    "
        + f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}  "
    )


CYSTEINE_ATOMS: tuple[tuple[str, tuple[float, float, float], str], ...] = (
    ("N", (-0.664, -1.578, -0.633), "N"),
    ("CA", (-0.105, -0.229, -0.633), "C"),
    ("C", (1.405, -0.269, -0.633), "C"),
    ("O", (2.034, -1.337, -0.633), "O"),
    ("CB", (-0.674, 0.537, 0.577), "C"),
    ("SG", (-0.163, 2.270, 0.535), "S"),
    ("OXT", (2.131, 0.963, -0.633), "O"),
    ("H", (-0.036, -2.457, -0.633), "H"),
    ("H2", (-1.244, -1.644, 0.190), "H"),
    ("HA", (-0.420, 0.277, -1.564), "H"),
    ("HB2", (-0.349, 0.082, 1.535), "H"),
    ("HB3", (-1.778, 0.509, 0.585), "H"),
    ("HG", (0.749, 2.191, 1.501), "H"),
    ("HXT", (2.294, 1.239, 0.272), "H"),
)
"""Name, coordinates and element of each atom of a free neutral cysteine"""


def cysteine_pair_pdblines(
    res_name: str,
    sulfur_distance: float,
    keep_hg: bool = False,
) -> list[str]:
    """
    PDB lines for two free cysteines whose sulfurs are ``sulfur_distance`` Å apart.

    The second cysteine is the first translated along the S-H bond, so the
    sulfurs are placed as in a disulfide. The cysteines are in chains ``A`` and
    ``B``, have no CONECT records, and have no ``HG`` atoms unless ``keep_hg``
    is ``True``.
    """
    coordinates = {name: xyz for name, xyz, _ in CYSTEINE_ATOMS}
    s_to_h = [h - s for h, s in zip(coordinates["HG"], coordinates["SG"])]
    length = math.hypot(*s_to_h)
    shift = tuple(sulfur_distance * component / length for component in s_to_h)

    lines: list[str] = []
    for res_seq, chain_id, offset in ((1, "A", (0.0, 0.0, 0.0)), (2, "B", shift)):
        for name, (x, y, z), element in CYSTEINE_ATOMS:
            if name == "HG" and not keep_hg:
                continue
            xyz = (x + offset[0], y + offset[1], z + offset[2])
            lines.append(pdb_atom_line(len(lines) + 1, name, res_name, res_seq, xyz, element, chain_id))
    return [*lines, "END"]
