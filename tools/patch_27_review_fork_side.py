"""patch_27 (2026-11-26): fork-side findings of review/INDEPENDENT_two_ways_review (nos. 8, 10).
 - fork_split.py: the small-unit view (fork/<G>/small_lane) was read by nothing and was chosen by size bin: removed. The stage now only
   writes the path tables (all copies) and the two report tables.
 - gsplit: path tables compared with step 03 by md5 (the title says identical), a missing pristine table is a FAIL line, not a traceback.
 - fork_evidence gets its POS- / NEG- real classes from config (optional keys of the genome).
 - gfork (run as gsplit, after fork_evidence): one evidence row per class, every unresolved has a reason."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sub(path, pairs):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read()
    for old, new in pairs:
        if s.count(old) != 1: sys.exit(f'!! {path}: {s.count(old)} x {old[:80]!r}')
        s = s.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, 'ok')


sub('code/fork_split.py', [
 ("  small-unit view  <run>/fork/<G>/small_lane/<set>/                      the copies whose size bin is micro or mini, a second view of\n"
  "                                                                        the same coordinates for the small-repeat / E path\n", ""),
 ("A copy with a small unit is in BOTH the satDNA path and the small-unit view. Labels come from fork_evidence.py (sequence evidence),\n"
  "never from length.",
  "The E way does not read a view chosen by unit size: it reads every tract of every array (e_seed_tracts.py). Labels come from\n"
  "fork_evidence.py (sequence evidence), never from length. (A small-unit view fork/<G>/small_lane existed until review no. 10: nothing read it.)"),
 ("                     --sat existing=<dir> --sat new=<dir> --small <run>/fork/<G>/small_lane --sink <run>/fork/<G>\"\"\"",
  "                     --sat existing=<dir> --sat new=<dir> --sink <run>/fork/<G>\"\"\""),
 ("ap.add_argument('--sat', action='append', required=True, help='set=<satDNA-path folder>'); ap.add_argument('--small', required=True); ap.add_argument('--sink', required=True)",
  "ap.add_argument('--sat', action='append', required=True, help='set=<satDNA-path folder>'); ap.add_argument('--sink', required=True)"),
 ("src = os.path.join(a.pristine, st); smalldir = os.path.join(a.small, st); os.makedirs(satdir, exist_ok=True); os.makedirs(smalldir, exist_ok=True)",
  "src = os.path.join(a.pristine, st); os.makedirs(satdir, exist_ok=True)"),
 ("             open(os.path.join(satdir, '03_monomer_copies.tsv.tmp'), 'w', encoding='utf-8', newline='') as fs, \\\n"
  "             open(os.path.join(smalldir, '03_monomer_copies.tsv.tmp'), 'w', encoding='utf-8', newline='') as fm:\n"
  "            head = fi.readline(); fs.write(head); fm.write(head); h = head.rstrip('\\r\\n').split(TAB)",
  "             open(os.path.join(satdir, '03_monomer_copies.tsv.tmp'), 'w', encoding='utf-8', newline='') as fs:\n"
  "            head = fi.readline(); fs.write(head); h = head.rstrip('\\r\\n').split(TAB)"),
 ("                fs.write(line)                              # EVERY copy stays on the satDNA path\n"
  "                if ln == 'small': fm.write(line)            # ... and small units are also in the view\n",
  "                fs.write(line)                              # EVERY copy stays on the satDNA path\n"),
 ("        os.replace(os.path.join(smalldir, '03_monomer_copies.tsv.tmp'), os.path.join(smalldir, '03_monomer_copies.tsv'))\n", ""),
 ("        with open(os.path.join(src, '03_array_consensus.tsv'), encoding='utf-8', newline='') as fh, open(os.path.join(smalldir, '03_array_consensus.tsv'), 'w', encoding='utf-8', newline='') as fo:\n"
  "            head_c = fh.readline(); fo.write(head_c); cc = head_c.rstrip('\\r\\n').split(TAB); ia, ik = cc.index('array_id'), cc.index('monomer_class')\n"
  "            for line in fh:\n"
  "                f = line.rstrip('\\r\\n').split(TAB)\n"
  "                if (f[ia], f[ik]) in used['small']: fo.write(line)\n"
  "        for d in (satdir, smalldir):\n", "        for d in (satdir,):\n"),
 ("lane = size bin of the unit: 'satDNA' = sat_min bp or more, 'small' = micro or mini (those copies are also in the small-unit view)",
  "lane = size bin of the unit, a REPORT row only: 'satDNA' = sat_min bp or more, 'small' = micro or mini"),
 ("micro or mini {n[\"small\"]} ({bp[\"small\"] / 1e6:.2f} Mb, also in the small-unit view)')", "micro or mini {n[\"small\"]} ({bp[\"small\"] / 1e6:.2f} Mb)')"),
])

sub('dag/stages.toml', [
 ('title = "PATH TABLES: every copy stays on the satDNA path (out/, new03_<G>/); small-unit view for the E path; sink table"', 'title = "PATH TABLES: every copy stays on the satDNA path (out/, new03_<G>/); size-bin and sink report tables"'),
 ('           "{run}/fork/{g}/small_lane/existing/03_monomer_copies.tsv", "{run}/fork/{g}/small_lane/new/03_monomer_copies.tsv", "{run}/fork/{g}/unrouted_segments.tsv", "{run}/fork/{g}/lane_summary.tsv"]',
  '           "{run}/fork/{g}/unrouted_segments.tsv", "{run}/fork/{g}/lane_summary.tsv"]'),
 ('"--sat", "existing={out}", "--sat", "new={new}", "--small", "{run}/fork/{g}/small_lane", "--sink", "{run}/fork/{g}"]]', '"--sat", "existing={out}", "--sat", "new={new}", "--sink", "{run}/fork/{g}"]]'),
 ('  "non-exclusive | fork_split.py | every step-03 copy is written to the satDNA path, byte-identical to step 03; a copy with a micro or mini unit is ALSO in the small-unit view",',
  '  "non-exclusive | fork_split.py | every step-03 copy is written to the satDNA path, byte-identical to step 03; the E way reads every tract of every array through stage e_seeds, not a view by unit size",'),
 ('  "small-unit view | fork_split.py | fork/<G>/small_lane/<set>/: the same tables restricted to micro and mini units, read by the small-repeat / E path",\n', ''),
 ('"--fasta", "{g.fasta}", "--dest", "{run}/fork/{g}", "--workers", "{s.workers}"]]',
  '"--fasta", "{g.fasta}", "--dest", "{run}/fork/{g}", "--workers", "{s.workers}", "--baseline-classes={g.evidence_baseline_classes|}", "--pos-families={g.evidence_pos_families|}"]]'),
 ('after = ["fork_split"]\ninputs = ["@each:{run}/fork/{g}/lane_summary.tsv", "@each:{run}/fork/{g}/route_segments.tsv"]',
  'after = ["fork_split", "fork_evidence"]\ninputs = ["@each:{run}/fork/{g}/lane_summary.tsv", "@each:{run}/fork/{g}/route_segments.tsv", "@each:{run}/fork/{g}/evidence_classes.tsv", "@each:{run}/fork/{g}/evidence_summary.tsv"]'),
 ('title = "GATE gsplit: no copy leaves the satDNA path (path tables = step 03); the size bins add up"', 'title = "GATE gsplit: path tables identical to step 03 (md5); one evidence row per class, every unresolved with a reason"'),
])

sub('code/gates_v50.py', [
 ("            if os.path.exists(pr): g.check(os.path.exists(pt) and nrows(pt) == nrows(pr), f'gsplit_allcopies_{st}_{G}', f'satDNA path {nrows(pt) if os.path.exists(pt) else \"missing\"} copies = step 03 {nrows(pr)} copies (no copy leaves the path)')\n",
  "            if not os.path.exists(pr): g.check(False, f'gsplit_pristine_{st}_{G}', f'{pr} missing: the path tables cannot be compared with step 03'); ok = False; continue\n"
  "            same = os.path.exists(pt) and md5file(pt) == md5file(pr)      # review two-ways no. 8: identical, not only the same row count\n"
  "            g.check(same, f'gsplit_allcopies_{st}_{G}', f'satDNA path table {\"identical to\" if same else \"DIFFERS from (or is missing)\"} the step-03 table ({nrows(pr)} copies): no copy leaves the path')\n"
  "        ev = os.path.join(a.tree, 'fork', G, 'evidence_classes.tsv')\n"
  "        if not os.path.exists(ev): g.check(False, f'gsplit_evidence_{G}', f'{ev} missing (stage fork_evidence)'); continue\n"
  "        E = rd(ev); keys = collections.Counter((r['set'], r['array_id'], r['monomer_class']) for r in E); rc = {(r['set'], r['array_id'], r['monomer_class']) for r in rd(os.path.join(a.tree, 'fork', G, 'route_classes.tsv'))}\n"
  "        g.check(set(keys) == rc and all(v == 1 for v in keys.values()), f'gsplit_evidence_rows_{G}', f'classes with a size-bin row {len(rc)}, with exactly one evidence row {sum(1 for k, v in keys.items() if v == 1 and k in rc)}')\n"
  "        nr = [r for r in E if r['evidence_label'] == 'unresolved' and not (r.get('label_reason') or '').strip()]; lab = collections.Counter(r['evidence_label'] for r in E)\n"
  "        g.check(not nr, f'gsplit_evidence_reasons_{G}', f'unresolved classes without a reason: {len(nr)}')\n"
  "        g.say('INFO', f'gsplit_evidence_labels_{G}', ' | '.join(f'{k} {v}' for k, v in sorted(lab.items())))\n"
  "    if not ok: g.done()\n"),
 ("def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\\t'))",
  "def rd(p): return list(csv.DictReader((l for l in open(p, newline='', encoding='utf-8') if not l.startswith('#')), delimiter='\\t'))\n"
  "def md5file(p):\n    import hashlib; h = hashlib.md5()\n    with open(p, 'rb') as fh:\n        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)\n    return h.hexdigest()"),
])

p = os.path.join(R, 'config', 'genomes.toml'); s = io.open(p, encoding='utf-8', newline='').read()
for G, fam in (('Gar', 'GarSat04'), ('Mac', 'MacSat03')):
    old = f'[genome.{G}]\nuse = true\n'
    if s.count(old) != 1: sys.exit(f'!! genomes.toml {G}')
    s = s.replace(old, old + '# fork_evidence real-class controls (optional). The table names classes by (set, array_id, monomer_class), so it is valid only\n'
                             '# while the step-03 tables equal those of the v4.9b run; a class not in the table is simply not a control.\n'
                             f'evidence_baseline_classes = "C:/satchain_v4.9b_2026-11-22/denovo_final_v49/{G}/classes_families.tsv"\n'
                             f'evidence_pos_families = "{fam}"\n')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('config/genomes.toml ok')
