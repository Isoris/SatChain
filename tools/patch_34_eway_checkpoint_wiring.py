"""patch_34 (2026-11-27): E way after checkpointing: calibration workers as a setting, sweep cache fingerprinted, checkpoint notes."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()


def block(sid):
    m = re.search(r'\[\[stage\]\]\nid = "' + re.escape(sid) + r'"\n.*?(?=\n\[\[stage\]\]|\Z)', s, re.S)
    if not m: sys.exit(f'!! no stage {sid}')
    return m


for sid in ('e_calibrate', 'e_calibrate_pos'):
    m = block(sid); b = m.group(0)
    if 'C4_WORKERS' in b: continue
    b2 = b.replace('\nmemcap = 4000\n', '\nenv = { C4_WORKERS = "{s.e_calib_workers}" }\nmemcap = 4000\n', 1)
    if b2 == b: sys.exit(f'!! memcap anchor in {sid}')
    s = s[:m.start()] + b2 + s[m.end():]
m = block('e_sweep'); b = m.group(0)
b2 = b.replace("Its cache_<G>.pkl is reused without a version check (review G5 no. 6): a new run root starts without a cache",
               "Its cache_<G>.pkl is fingerprinted (params file); a cache that does not match is moved aside, never reused (fixes review G5 no. 6)")
s = s[:m.start()] + b2 + s[m.end():]
NOTE = ' Checkpointed per unit (code/checkpoint.py, 2026-11-27): a stopped run resumes; --fresh / SATCHAIN_FRESH=1 restarts.'
for sid in ('e_seeds', 'e_scan', 'e_guided', 'e_sweep', 'e_calibrate', 'e_calibrate_pos', 'e_library', 'rejoin'):
    m = block(sid); b = m.group(0)
    if 'Checkpointed per unit' in b: continue
    b2 = re.sub(r'(\nsource = ".*?)"(\s*)$', lambda mm: mm.group(1) + NOTE + '"' + mm.group(2), b, count=1, flags=re.S)
    if b2 == b: b2 = b.rstrip('\n') + '\n# ' + NOTE.strip() + '\n'
    s = s[:m.start()] + b2 + s[m.end():]
io.open(p, 'w', encoding='utf-8', newline='').write(s)
q = os.path.join(R, 'config', 'settings.toml'); t = io.open(q, encoding='utf-8', newline='').read()
if 'e_calib_workers' not in t:
    a = 'e_min_seed_bp = 0\n'
    if t.count(a) != 1: sys.exit('!! settings anchor')
    t = t.replace(a, a + 'e_calib_workers = 2                 # worker processes of c4_calibrate.py (units seeded from their own key since 2026-11-27, so the result does not depend on it)\n')
    io.open(q, 'w', encoding='utf-8', newline='').write(t)
print('ok')
