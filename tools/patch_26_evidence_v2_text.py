"""patch_26 (2026-11-26): stage text of fork_evidence for tests v2 (adjacent-window identity; array_run stretch)."""
import io, os, sys
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
P = [
 ('  "stretch | fork_evidence.py | longest block of consecutive copies of a class (gap <= one unit), else the interleaved block; FASTA through the .fai, cap 20 kb",',
  '  "stretch | fork_evidence.py | longest block of consecutive copies of a class (own), else the interleaved block, else the tandem run of sister classes at the same unit (array_run); the type used is a column; FASTA through the .fai, cap 20 kb",'),
 ('  "tests | fork_evidence.py | R1 distinct, R2 periodic, R3 motif-explained (delta from NEG-microsat, recomputed for 1-6 and 1-9 bp), R4 support",',
  '  "tests v2 | fork_evidence.py | periodicity = identity of each unit window to the next (edlib, start free within 6 %, so length variation and a consensus off the spacing do not break it) against 50 shuffles; R1 distinct, R2 periodic, R3 motif-explained (delta and motif floor from NEG-microsat, recomputed for 1-6 and 1-9 bp), R4 support; the fixed-lag reading of v4.9 is kept in columns _fixedlag",'),
 ('  "label | fork_evidence.py | motif_tract / compound_module / monomer_satellite / unresolved with reason; size bin = report column under both rule sets",',
  '  "label + independent fields | fork_evidence.py | motif_tract / compound_module / monomer_satellite / unresolved with reason; and on every class whatever its label: tract motif, tract share of the unit, E part, module test result, stretch period; size bin = report column under both rule sets",'),
 ('NOT VALIDATED as a classifier yet (2026-11-26: MacSat03 / GarSat04 classes only partly monomer_satellite): the labels are annotation columns and decide no step of the chain"',
  'Test-tree result 2026-11-26 with tests v2: POS- GarSat04 61 of 61 classes, MacSat03 52 of 54; NEG- Micro 1 class per genome labelled monomer_satellite. The labels are annotation columns and decide no step of the chain"'),
]
for old, new in P:
    if s.count(old) != 1: sys.exit(f'!! {s.count(old)} x {old[:60]!r}')
    s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
