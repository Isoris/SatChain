"""patch_09_epm_bothsets.py: BUG FIX (review G5 no. 3). The E module tests read the step-03 tables of the MAIN array set only
(epm_common.STEP03 = out/...), so arrays of the new set never got a host monomer period and the result 'no >= 100-bp monomer with
E support' was understated. Fix without touching the test code: a new stage (e_step03_both) writes one folder per genome with the
consensus and copy tables of BOTH sets concatenated, and STEP03 points to it. Array ids are unique across the sets."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch, CODE

p = Patch('epm_common.py')
p.rep("STEP03 = f'{V9}/out/fClaHyb_{{G}}_satellites'", "STEP03 = f'{EX}/step03_both/{{G}}'   # v5.0: main + new set together (stage e_step03_both); was the main set only",
      'BUG FIX (review G5 no. 3): STEP03 points to <run>/epath/step03_both/<G> (main and new array set concatenated by stage e_step03_both); before, arrays of the new set got no host monomer period')
p.save()

p = Patch('stage_tools.py')
p.rep("  gaps     --fasta FA --out BED [--min-n 1]",
      "  concat   --src DIR [DIR ...] --dest DIR --files F [F ...]   one table per name from several folders (header once); MANIFEST_md5.tsv\n  gaps     --fasta FA --out BED [--min-n 1]",
      'new command concat (tables of the main and the new array set in one folder)')
p.rep("    p = sub.add_parser('sizes');", "    p = sub.add_parser('concat'); p.add_argument('--src', nargs='+', required=True); p.add_argument('--dest', required=True); p.add_argument('--files', nargs='+', required=True)\n    p = sub.add_parser('sizes');", 'concat: arguments')
p.rep("    elif a.cmd in ('gaps', 'sizes'):",
      """    elif a.cmd == 'concat':
        os.makedirs(a.dest, exist_ok=True)
        for f in a.files:
            n = 0; head = None
            with open(os.path.join(a.dest, f), 'w', encoding='utf-8', newline='\\n') as fo:
                for d in a.src:
                    sp = os.path.join(d, f)
                    if not os.path.exists(sp): sys.exit(f'!! concat: {sp} missing')
                    with open(sp, encoding='utf-8') as fi:
                        h = fi.readline()
                        if head is None: head = h; fo.write(h if h.endswith('\\n') else h + '\\n')
                        elif h != head: sys.exit(f'!! concat: {sp} has another header than the first table')
                        for line in fi: fo.write(line); n += 1
            print(f'{f}: {n} rows from {len(a.src)} folders -> {a.dest}')
        manifest(a.dest, a.files)
    elif a.cmd in ('gaps', 'sizes'):""", 'concat: implementation (stops when headers differ)')
p.save()
