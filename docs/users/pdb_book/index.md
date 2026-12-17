# The Pablo Book - Advanced usage of `Topology.from_pdb`

Pablo is our code-name for the logic behind the `Topology.from_pdb` method. Pablo is designed to achieve the following goals:

- Never infer chemistry from coordinates, so that strained conformations
  are accepted (stereochemistry is the exception)
- Never guess chemistry; chemistry is always a deterministic,
  non-heuristic output of the PDB file, the residue library, and the
  additional definitions
- Always reject ambiguity; if the PDB file could mean more than one
  thing, refuse to load it and give the user a clear error
- Be resonance form agnostic; a different resonance form of the same
  chemistry does not count as ambiguous
- Let the user load their file; give the user full control over what
  chemistry is assigned by making the residue library customizable, and
  allow graph-based matches as well as name-based matches so that the
  user can find a way to load their file
- Follow the PDB spec as closely as possible

Pablo's primary anti-goal is to load every PDB file without user input. Instead, Pablo provides tools to teach Pablo about the user's PDB files and establish consistent idioms in their PDB file usage across their software stack. This "book" describes these tools and advanced usage of Pablo.

:::{toctree}
---
caption: The Pablo Book
glob: true
numbered: 3
titlesonly: true
---
*-*
:::
