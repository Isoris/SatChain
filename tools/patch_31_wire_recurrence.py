"""patch_31 (2026-11-26): the recurrence analysis is WIRED (rec_tokens, rec_profile, rec_controls, rec_sequence, rec_assemble, grec),
replacing the external stage 'recurrence' (mp01-mp07 stay in the tree as the baseline). Blocks = the builder's proposal file, with the
genomes taken from the driver (SATCHAIN_REC_GENOMES = "@driver")."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = 'D:/satchain_v5.0_tests_2026-11-25/mssp_v50/PROPOSED_stage_blocks_rec_2026-11-26.toml'
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "rec_profile"' in s: sys.exit('already applied')
new = io.open(SRC, encoding='utf-8').read().replace('\r\n', '\n')
new = '\n'.join(l for l in new.split('\n') if not l.startswith('#')).strip() + '\n'
if new.count('[[stage]]') != 6: sys.exit('!! expected 6 blocks')
if new.count('SATCHAIN_REC_GENOMES = "@each:{g}"') != 4: sys.exit('!! env genomes')
new = new.replace('SATCHAIN_REC_GENOMES = "@each:{g}"', 'SATCHAIN_REC_GENOMES = "@driver"')
new = new.replace('source = "NEW rec01_profile.py (replaces mp01 + the calls of mp05).',
                  'source = "NEW rec01_profile.py (replaces mp01 + the calls of mp05). Diagnosis of the v4.9 failure (0 of 240 planted): the threshold came from window-shuffled copies but the call compared with order-2 Markov copies of OTHER loci, a third of which are periodic themselves. Pilot (50 loci, 720 planted sequences): LOCAL 421 of 424 POS-, 5 of 200 NEG-; GLOBAL 95 of 96, 0 of 600; DISPERSED 116 of 116 in its stated range, 0 of 516 (v1: 99 of 116, 102 of 516). NOT RUN on all loci yet.')
m = re.search(r'\[\[stage\]\]\nid = "recurrence"\n.*?(?=\n\[\[stage\]\]|\Z)', s, re.S)
if not m: sys.exit('!! old recurrence stage not found')
s = s[:m.start()] + new.rstrip('\n') + s[m.end():]
old = 'after = ["compare", "merge", "ghor", "garch"]'
if s.count(old) != 1: sys.exit('!! gfinal')
s = s.replace(old, 'after = ["compare", "merge", "ghor", "garch", "grec"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
