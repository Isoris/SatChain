"""satutils (2026-11-17): small reusable pieces for satellite-DNA work, collected from the scripts of the SatChain v4.8 fresh run so
they are written once and tested (author: "identify the things so that we can code small modules in utils so that it can be reused
for ever"). Sequence only; no project paths inside the functions.
  seq        rc, circular identity of two units, lining a copy up on a reference monomer (project, project_anchored), self period
  io         genome reader by .fai, streaming the step-03 copy table (with the touching neighbour of every copy), small table helpers
  positions  consensus, variable and linked positions, base composition per position, single-copy and rare changes
  versions   versions of the monomer inside an array, the array as a string, repeating order (lag profile) and tandem motifs
  trees      neighbour joining, re-rooting on an outgroup, Fitch parsimony with direction of change
  paint      which reference version each stretch of a copy matches (hidden Markov model along the informative positions)
  plot       colours, page header, provenance line, side bars for gallery pages (text stays selectable)
Tests: python -E -P code/satutils/test_satutils.py
Contributions of other scripts / agents: one file per contributor in code/satutils_contrib/ (merged here after review)."""
from . import seq, io, positions, versions, trees, paint, plot
__all__ = ['seq', 'io', 'positions', 'versions', 'trees', 'paint', 'plot']
