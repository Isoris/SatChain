"""patch_11_fork_fields.py (2026-11-26), found by tests/run_claims.py:
  fork_route.py / fork_split.py  a table line was split with a field limit and without removing the line break, so a column that is the
      LAST column of the table kept '\\n'. In the real step-03 tables the columns read are not last, so no number changes; with
      another column order 'complete' would not have been recognised and every segment would have been 'no confident copy'.
  satutils/plot.py  imported satellite_style from F:/data/SatChain/figures/paper_figures/code; the module is in the tree."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch
p = Patch('fork_route.py')
p.rep("                f = line.split(TAB, max(iA, iC, iS, iE, iK, iI, iT, iL) + 1)", "                f = line.rstrip('\\n').split(TAB, max(iA, iC, iS, iE, iK, iI, iT, iL) + 1)",
      'BUG FIX (claims test C04): the line break is removed before the fields are read (a column read as the last column kept it)'); p.save()
p = Patch('fork_split.py')
p.rep("                f = line.split(TAB, cut); key = (f[ja], f[jk]); ln = lane.get(key)", "                f = line.rstrip('\\n').split(TAB, cut); key = (f[ja], f[jk]); ln = lane.get(key)",
      'BUG FIX (claims test C04): same line-break fix as fork_route.py'); p.save()
p = Patch('satutils/plot.py')
p.rep("sys.path.insert(0, r'F:\\data\\SatChain\\figures\\paper_figures\\code'); import satellite_style as ST", "sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import satellite_style as ST",
      'PATH (claims test C21): satellite_style imported from the tree, not from F:/data/SatChain/figures'); p.save()
