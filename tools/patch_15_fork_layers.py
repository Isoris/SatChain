"""patch_15_fork_layers.py (2026-11-26): the fork is non-exclusive (author's design, 2026-11-21 decision). Default fork_mode = layers:
every copy stays on the satDNA path; the small-unit tables are a VIEW; 'split' is kept only to reproduce the first v5.0 numbers."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def sub(path, pairs):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read(); n = 0
    for old, new in pairs:
        if new in s and old not in s: continue
        if s.count(old) != 1: sys.exit(f'!! {path}: expected 1 occurrence, found {s.count(old)}: {old[:70]!r}')
        s = s.replace(old, new); n += 1
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, n, 'replacements')

sub('code/fork_split.py', [
 ('"""fork_split.py (SatChain v5.0, 2026-11-26; NEW): THE SPLIT of the fork. Writes the step-03 tables each lane works on.',
  '"""fork_split.py (SatChain v5.0, 2026-11-26; NEW; revised the same day): the PATH TABLES of the fork. The fork is NON-EXCLUSIVE\n'
  '(author decision 2026-11-21; docs/SPEC_fork_evidence_layers_v5.0.md): in the default mode `layers` every step-03 copy stays on the\n'
  'satDNA path, the small-unit tables are a second VIEW of the same coordinates, and labels come from fork_evidence.py, not from length.'),
 ("--mode split     (the author's design) each lane holds only its own copies and classes: the satDNA path sees units >= sat_min bp.\n"
  "--mode annotate  (the v4.9b behaviour, kept for comparison with earlier runs) the satDNA-lane folders hold ALL copies; the fork is\n"
  "                 then a label, and the small-repeat lane folder is still written.",
  "--mode layers    (DEFAULT, the author's design) the satDNA-path folders hold ALL copies (byte-identical to step 03); the small-unit\n"
  "                 folder holds the copies whose size bin is micro or mini, as a view for the small-repeat / E path. A copy can be in both.\n"
  "--mode annotate  old name of `layers` (accepted).\n"
  "--mode split     NOT the design (the first v5.0 build, 2026-11-26 morning): 100 bp decides one exclusive lane per copy. Kept only so\n"
  "                 the numbers of that build can be reproduced; it prints a warning and the gates mark the run as not comparable."),
 ("ap.add_argument('--mode', choices=['split', 'annotate'], required=True)", "ap.add_argument('--mode', choices=['layers', 'annotate', 'split'], required=True)"),
 ("a = ap.parse_args(); G = a.genome; sat = dict(x.split('=', 1) for x in a.sat); os.makedirs(a.sink, exist_ok=True)",
  "a = ap.parse_args(); G = a.genome; sat = dict(x.split('=', 1) for x in a.sat); os.makedirs(a.sink, exist_ok=True)\n"
  "    if a.mode == 'layers': a.mode = 'annotate'\n"
  "    if a.mode == 'split': print('!! WARNING fork_split --mode split: an exclusive 100-bp lane split is NOT the design (2026-11-21 decision); use fork_mode = layers')"),
 ("+ ('; mode annotate: the satDNA-lane folder holds ALL copies' if a.mode == 'annotate' else ''))",
  "+ ('; mode layers: the satDNA-path folder holds ALL copies, the small-unit folder is a view' if a.mode == 'annotate' else ''))"),
 ("summ.append([G, st, a.mode, rule, ln, n[ln], bp[ln], len(used[ln]), len({k[0] for k in used[ln]})]); tot[ln] += n[ln]",
  "summ.append([G, st, MODE, rule, ln, n[ln], bp[ln], len(used[ln]), len({k[0] for k in used[ln]})]); tot[ln] += n[ln]"),
 ("summ.append([G, st, a.mode, rule, 'all (copies read)', n['in'], bp['satDNA'] + bp['small'], len(lane), len({k[0] for k in lane})]); tot['in'] += n['in']",
  "summ.append([G, st, MODE, rule, 'all (copies read)', n['in'], bp['satDNA'] + bp['small'], len(lane), len({k[0] for k in lane})]); tot['in'] += n['in']\n"
  "        summ.append([G, st, MODE, rule, 'satDNA path (copies written)', n['in'] if a.mode == 'annotate' else n['satDNA'], bp['satDNA'] + (bp['small'] if a.mode == 'annotate' else 0), '', ''])"),
 ("    rule = ROUTE[0]['size_rule'] if ROUTE else sizerule.active(); summ = []; tot = collections.Counter()",
  "    rule = ROUTE[0]['size_rule'] if ROUTE else sizerule.active(); summ = []; tot = collections.Counter(); MODE = 'split' if a.mode == 'split' else 'layers'"),
])
sub('config/settings.toml', [
 ('# ---- the fork: "split" = the satDNA path (definitions, catalogue, architecture) sees only units >= 100 bp and the small-repeat path\n'
  '#      gets the rest (the author\'s design); "annotate" = every copy stays in the satDNA path and the fork is a label (v4.9b behaviour,\n',
  '# ---- the fork is NON-EXCLUSIVE (author decision 2026-11-21): "layers" = every copy stays on the satDNA path, the small-repeat / E path\n'
  '#      reads the same coordinates, labels come from evidence (fork_evidence.py) and 100 bp is a report column. "split" = the first\n'
  '#      v5.0 build (100 bp decides one lane per copy): NOT the design, kept only to reproduce its numbers (\n'),
 ('fork_mode = "split"', 'fork_mode = "layers"'),
])
