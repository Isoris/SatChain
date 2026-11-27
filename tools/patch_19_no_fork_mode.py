"""patch_19 (2026-11-26, author: "by default it runs all, why do we even have a fork mode"): the fork mode is removed everywhere.
The chain always runs on everything; a reader who wants only large units filters the final tables (setting report_views)."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def sub(path, pairs, rx=()):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read()
    for old, new in pairs:
        if s.count(old) != 1: sys.exit(f'!! {path}: {s.count(old)} x {old[:70]!r}')
        s = s.replace(old, new)
    for pat, new in rx:
        s, k = re.subn(pat, lambda m: new, s, flags=re.S)
        if k != 1: sys.exit(f'!! {path}: regex {pat[:50]!r} matched {k}')
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, 'ok')

sub('code/gates_v50.py', [
 ("SPLIT = str(sc5.switch('fork_mode', 'annotate')) == 'split'", "SPLIT = False     # v5.0 (2026-11-26): the fork mode is removed; the satDNA path always holds every copy, so every baseline check is a check"),
 ("        g.check(mode == {'split' if SPLIT else 'layers'}, f'gsplit_mode_{G}', f'path tables were written with mode {sorted(mode)}; the settings say {\"split\" if SPLIT else \"layers\"}')\n", ""),
 ("        mode = {r['fork_mode'] for r in rd(os.path.join(a.tree, 'fork', G, 'lane_summary.tsv'))}\n", ""),
], rx=[(r"        if SPLIT: g\.say\('WARN', f'gsplit_design_\{G\}'[^\n]*\n", "")])
sub('dag/stages.toml', [('"--genome", "{g}", "--mode", "{s.fork_mode}", "--pristine"', '"--genome", "{g}", "--pristine"'),
 ('  "non-exclusive | fork_split.py --mode layers | every', '  "non-exclusive | fork_split.py | every'),
 ('read: ALL copies (mode split, units >= 100 bp only, is not the design and is kept only to reproduce the first build)",', 'read: ALL copies",')],
 rx=[(r'(?<=the satDNA path now READS the fork\. )[^\n]*?(?=It replaces stage03)', 'There is no fork mode: every copy stays on the satDNA path and the small-unit tables are a second view (author, 2026-11-26). ')])
sub('config/settings.toml', [], rx=[(r'# ---- the fork is NON-EXCLUSIVE.*?fork_mode = "layers"\n',
 '# ---- the fork is NON-EXCLUSIVE and has no mode: the chain always runs on every unit size (docs/SPEC_fork_evidence_layers_v5.0.md).\n'
 '#      For readers who want only the large units, the FINAL tables are also written as filtered views (code/report_views.py):\n'
 '#      "all" = everything; "unit_ge_100bp" = unit of 100 bp or more; "monomer_satellite" = that evidence label, any length.\n'
 'report_views = "all unit_ge_100bp monomer_satellite"\n')])
sub('tests/run_claims.py', [
 ("def split(mode):\n    d = os.path.join(TMP, mode)", "def split(mode):\n    d = os.path.join(TMP, mode)   # mode = folder name only: fork_split has no mode"),
 ("'--genome', 'X', '--mode', mode, '--pristine'", "'--genome', 'X', '--pristine'"),
 ("DS, RS = split('split'); DA, RA = split('layers')", "DA, RA = split('layers')"),
 ("fork_split.py --mode layers')", "fork_split.py')"),
 ("NON-EXCLUSIVE FORK (default mode layers)", "NON-EXCLUSIVE FORK (no mode)"),
], rx=[(r"@claim\('C06'.*?(?=@claim\('C07')", 
  "@claim('C06', 'The fork has no mode: fork_split takes no --mode and the settings have no fork_mode; large-unit readers get filtered views of the final tables', 'unit: argument list of fork_split.py; config/settings.toml')\n"
  "def _():\n    src = open(os.path.join(CODE, 'fork_split.py'), encoding='utf-8').read(); cfg = open(os.path.join(ROOT, 'config', 'settings.toml'), encoding='utf-8').read()\n"
  "    ok = \"add_argument('--mode'\" not in src and not re.search(r'^fork_mode', cfg, re.M) and re.search(r'^report_views', cfg, re.M) is not None and len(rd(os.path.join(DA, 'sink', 'unrouted_segments.tsv'))) == 3\n"
  "    return ok, 'no --mode, no fork_mode, report_views set; sink table 3 rows'\n\n"),
 (r"@claim\('C25'.*?return ok, '; '\.join\(det\)\n",
  "@claim('C25', 'On real tables every step-03 copy is on the satDNA path (path tables = step 03)', 'tree: row counts of out/ and new03_<G>/ against s03_pristine')\n"
  "def _():\n    if not RUN or not os.path.isdir(tree('s03_pristine')): return None\n    import sc5; det = []; ok = True\n    for G in GEN:\n"
  "        for st, d in (('existing', os.path.join(RUN, 'out', f'{sc5.prefix(G)}_satellites')), ('new', os.path.join(RUN, f'new03_{G}'))):\n"
  "            a = tree('s03_pristine', G, st, '03_monomer_copies.tsv'); b = os.path.join(d, '03_monomer_copies.tsv')\n"
  "            if not (os.path.exists(a) and os.path.exists(b)): continue\n"
  "            same = md5(a) == md5(b); ok = ok and same; det.append(f'{G} {st}: ' + ('identical' if same else 'DIFFERS'))\n"
  "    return (ok, '; '.join(det)) if det else None\n")])
sub('tools/build_dag_page.py', [("'units of 100 bp or more' if SW.get('fork_mode') == 'split' else 'all copies (mode annotate)'", "'all copies'")])
