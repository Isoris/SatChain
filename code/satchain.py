"""satchain.py (2026-11-17): one small command for the extras of SatChain (the chain itself runs with run_chain_fresh.sh).
usage: python -E -P code/satchain.py <command> [arguments of the command]
commands:
  asm-repair   assembly gaps and fragments inside satellite arrays that could be flipped; says per fragment 'looks reversed' /
               'cannot tell' and per gap 'looks good' / 'not checked'. It only flags, the assembly is not edited.
               (code/misc/assembly_flags.py --switches <folder> --loci <tsv> --gaps GENOME=gaps.bed --out <folder>; -h for help)"""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
COMMANDS = {'asm-repair': 'misc/assembly_flags.py'}      # add a line per extra
if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS: sys.exit(__doc__)
sys.exit(subprocess.call([sys.executable, '-E', '-P', os.path.join(HERE, COMMANDS[sys.argv[1]])] + sys.argv[2:]))
