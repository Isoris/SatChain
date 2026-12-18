#!/usr/bin/env python3
"""pin_scripts.py (NEW 2026-12-18): the sha256 of every script of the tree, in docs/SCRIPT_PINS.tsv.
  write    write the pins of the scripts as they are now (after a change that was tested; commit the file with the change)
  verify   compare the tree with the pins: exit 0 equal, 1 different (each changed, added or removed script is listed)
Line ends do not count (hash over LF). Every `satchain_v5.py run` makes the same comparison and writes it in the run receipt; with
--require-pins it refuses. The freeze manifest of a run (satchain_v5.py freeze) stays the stricter check: it also covers config and inputs."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import freeze_lib as F


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ('write', 'verify'): sys.exit(__doc__)
    if sys.argv[1] == 'write': print(f'{F.pins_write(ROOT)} scripts pinned in {F.pins_path(ROOT)}')
    r = F.pins_check(ROOT); print(f'{r["state"]}: {r["n"]} pinned scripts, {len(r["differences"])} differences')
    for k, f in r['differences']: print(f'  {k:<8}{f}')
    return int(r['state'] != 'EQUAL')


if __name__ == '__main__': sys.exit(main())
