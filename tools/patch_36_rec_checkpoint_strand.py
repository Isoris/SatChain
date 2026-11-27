"""patch_36 (2026-11-27): recurrence stages after checkpointing and the strand-aware LOCAL / GLOBAL reading: outputs / source / title lines
from the builder's proposal file; every other line of each block (env with SATCHAIN_REC_GENOMES = "@driver", cmds, inputs) unchanged."""
import io, os, re, sys, tomllib
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = 'D:/satchain_v5.0_tests_2026-11-25/mssp_v50_strand/PROPOSED_stage_blocks_rec_checkpoint_strand_2026-11-27.toml'
prop = {d['id']: d for d in tomllib.load(open(SRC, 'rb'))['stage']}
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()


def tval(v):
    if isinstance(v, list):
        return '[' + ', '.join('"' + x + '"' for x in v) + ']'
    return '"' + v.replace('"', "'") + '"'


for sid, d in prop.items():
    m = re.search(r'\[\[stage\]\]\nid = "' + re.escape(sid) + r'"\n.*?(?=\n\[\[stage\]\]|\Z)', s, re.S)
    if not m: sys.exit(f'!! no stage {sid}')
    b = m.group(0)
    for key in ('outputs', 'source', 'title'):
        if key not in d: continue
        mk = re.search(r'^' + key + r' = (\[.*?\]|".*?")\n', b, re.S | re.M)
        if not mk: sys.exit(f'!! {sid}: no {key} line')
        b = b[:mk.start()] + f'{key} = {tval(d[key])}\n' + b[mk.end():]
    s = s[:m.start()] + b + s[m.end():]
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
