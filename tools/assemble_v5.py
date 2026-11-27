"""assemble_v5.py (2026-11-25): build code/ of the v5.0 tree from the old trees, one file per script name, each from its latest REAL
version. Old trees are only read. A file already in code/ is never overwritten (edits made for v5.0 stay); tools/SOURCES.tsv records
where every file came from (source path, md5 of the source, date, the other copies and why they were not taken).

Version rule (checked by diff and by the review of 2026-11-25, review/*_REPORT.md; 22 names have differing copies):
  repo (F:/data/SatChain_classify/satchain) > v4.9b (C:) > v4.9 > v4.8 fresh > v4.5, EXCEPT the overrides below.
  Folder or file dates are NOT the rule: array_architecture.py is taken from the v4.9 tree (the 2026-11-24 Gar gap fix is only there).
v4.5 scripts: only the ones v5.0 keeps (KEEP45) go to code/upstream_v45/ with their helper modules; the others are retired and packed,
unchanged, into retired/retired_v45_scripts.zip (F: has 1 MB clusters: one zip instead of 50 small files).
usage: python -B -P -X utf8 tools/assemble_v5.py [--dry]"""
import collections, csv, hashlib, os, shutil, sys, time, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code')
TREES = [('repo', r'F:\data\SatChain_classify\satchain'), ('v49b', r'C:\satchain_v4.9b_2026-11-22\code'), ('v49', r'F:\data\satellite_FISH\satchain_v4.9_2026-11-18\code'),
         ('v48f', r'F:\data\satellite_FISH\satchain_v4.8_fresh_2026-11-15\code'), ('v45', r'F:\data\satellite_FISH\pipeline_v4_5_fixed\scripts')]
OVERRIDE = {'array_architecture.py': ('v49', 'the 2026-11-24 fix (Gar gaps from gaps.fromFASTA.bed, line 225) exists only in the v4.9 tree copy; the v4.9b copy = the v4.8 copy')}
KEEP45 = {'01_trf_calls_extended.py', '02_satellite_arrays.py', '36_monomer_final.py', '31_array_monomer_profiles.py', '26_satellite_rearrangement_context.py',
          '03b_alt_decompose.py', '03b_builtin_decomposer.py', '03c_concordance.py', '35_array_definition_sweep.py', '02_compare_array_strategies.py',
          '20_array_kmer_mappability.py', '20b_genome_kmer_counts.py', '40_rare_kmer_anchors.py', '40b_make_anchor_pairs.py', '40c_anchor_blocks.py',
          '42_fish_handoff_tables.py', '43_lineage_probes.py', '46_te_insertion_age_domains.py', 'ckpt.py', 'v4_array_utils.py', 'faidx_lite.py', 'te_path.py', '00_env_check.sh'}
EXT = ('.py', '.sh', '.R'); SKIP_SUFFIX = ('.bak',)
dry = '--dry' in sys.argv


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


rows = collections.defaultdict(list)
for tag, root in TREES:
    if not os.path.isdir(root): sys.exit(f'!! source tree missing: {root}')
    for dp, dn, fn in os.walk(root):
        dn[:] = [d for d in dn if d != '__pycache__']
        for f in fn:
            if not f.endswith(EXT): continue
            p = os.path.join(dp, f); rel = os.path.relpath(p, root).replace(os.sep, '/')
            rows[rel].append((tag, md5(p), time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(p))), p))
prio = {t: i for i, (t, _) in enumerate(TREES)}
out, retired = [], []
for rel in sorted(rows):
    cands = sorted(rows[rel], key=lambda x: prio[x[0]])
    non45 = [c for c in cands if c[0] != 'v45']
    if rel in OVERRIDE:
        pick = next(c for c in cands if c[0] == OVERRIDE[rel][0]); why = OVERRIDE[rel][1]
    elif non45:
        pick = non45[0]; why = 'priority repo > v4.9b > v4.9 > v4.8 fresh' if len({c[1] for c in non45}) > 1 else 'all copies identical' if len(cands) > 1 else 'only copy'
    else:
        pick = cands[0]; why = 'v4.5 only'
    others = ' ; '.join(f'{t}={m[:8]}={d}' + ('' if m != pick[1] else ' (same)') for t, m, d, p in cands if p != pick[3])
    if not non45:
        if rel not in KEEP45: retired.append((rel, pick)); out.append((f'retired/retired_v45_scripts.zip:{rel}', *pick, others, 'retired v4.5 script (reason in STEP_REGISTER_v5.md)', '')); continue
        dest = 'code/upstream_v45/' + rel
    else:
        dest = 'code/' + rel
        if rel in KEEP45 and any(c[0] == 'v45' for c in cands) and rel in ('faidx_lite.py',):   # v4.5 scripts import their own sibling; give them the repo superset
            pass
    dp = os.path.join(ROOT, dest); state = 'copied'
    if os.path.exists(dp): state = 'kept (already in tree: ' + ('identical' if md5(dp) == pick[1] else 'EDITED for v5.0, see CHANGES.md') + ')'
    elif not dry: os.makedirs(os.path.dirname(dp), exist_ok=True); shutil.copy2(pick[3], dp)
    out.append((dest, *pick, others, why, state))
# helper modules the kept v4.5 scripts import from their own folder
for h in ('faidx_lite.py',):
    dp = os.path.join(CODE, 'upstream_v45', h)
    if not os.path.exists(dp) and not dry: shutil.copy2(os.path.join(CODE, h), dp)
if not dry:
    os.makedirs(os.path.join(ROOT, 'retired'), exist_ok=True)
    with zipfile.ZipFile(os.path.join(ROOT, 'retired', 'retired_v45_scripts.zip'), 'w', zipfile.ZIP_DEFLATED) as z:
        for rel, pick in retired: z.write(pick[3], rel)
    with open(os.path.join(HERE, 'SOURCES.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('v5_path\tsource_tree\tsource_md5\tsource_modified\tsource_path\tother_copies\twhy_this_copy\tstate\n')
        for r in out: fh.write('\t'.join(map(str, r)) + '\n')
c = collections.Counter(r[1] for r in out)
print(f'{len(out)} names: ' + ', '.join(f'{k} {v}' for k, v in c.items()) + f'; retired v4.5 scripts zipped: {len(retired)}')
