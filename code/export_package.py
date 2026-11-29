#!/usr/bin/env python3
"""export_package.py (SatChain v5.0; NEW 2026-11-29; author addendum 'Packaging: all analytical data, not only plotted results'): ONE export
of the report lane, made from the frozen outputs of the run and from nothing else. Canonical result tables, the source data of every
figure of the figure library, the supplementary exports and the numbers quoted in the text are all taken from the same files, by
code; no value is typed or copied by hand. NO DEPOSIT IS MADE OR CLAIMED: the package is a folder plus a list of what a repository
would receive.

RESULT SETS (the frozen outputs): <run>/satdna_report (DONE.json of satdna_report.py), <run>/run_family/<G> (DONE.json of
  run_family_tables.py), <run>/views (optional filtered copies of report_views.py), any --add name=<folder>.
  COMPLETE: every file of a set is exported whole (all runs, families, loci; controls, negative results such as no_E_detected or a
  candidate span without support, blank cells of absent inputs, status columns). Nothing is filtered or summarised here.
  FROZEN: a file must be listed in the DONE.json of its set with its present size; a file changed since is CHANGED_SINCE_DONE and
  the package is refused (exit 1). A set without DONE.json is exported with frozen_state NO_DONE_MARKER and listed as a warning.
PACKAGE (<out>/; default <run>/export_package)
  EXPORT_MANIFEST.tsv       one row per file: export_id (<set>/<file>), supplementary_data_id, role, source path / md5 / bytes / rows,
                            frozen_state, exported path / md5 (= source md5), completeness, software version, code commit, producer
                            script md5, config md5
  DATA_DICTIONARY.tsv       every column of every exported table: description, unit, where the description comes from
                            (dictionary / rule / NOT_DESCRIBED); NOT_DESCRIBED columns are counted in the log
  FIGURE_SOURCE_DATA.tsv    figure id -> its source-data table (the observations drawn, md5 now against md5 at render) -> every result
                            table it was drawn from (md5 at render against md5 now: SAME_FROZEN_OUTPUT or CHANGED_SINCE_RENDER) -> the
                            export_id of that table in this package; the source-data tables are copied to figure_source_data/
  TEXT_NUMBERS.tsv          the numbers a text can quote, each read by code from one cell of an exported table (table, row key,
                            column, md5); a value that is absent is NOT_AVAILABLE with its reason, never filled in
  REPOSITORY_EXPORTS.tsv    files of at least --repo-min-mb (PROPOSAL default 50): not copied; path, md5 and bytes for a repository
                            deposit. Raw reads and annotations that this lane does not change are never part of a set.
  tables/<set>/<file>       the copies;  README_PACKAGE.md;  PACKAGE_DONE.json (md5 of the five lists), written last
SUPPLEMENTARY DATA IDS  come from --sd-map (default config/supplementary_data_ids.tsv: columns export_id, supplementary_data_id; an
  export_id may end in * ). The ids of the SI inventories are kept as given there; an export without an entry is UNASSIGNED. This
  script never creates or renumbers an id.
--verify  re-reads a written package: every copy against its md5, the lists against PACKAGE_DONE.json (exit 1 on a difference).
usage: export_package.py [--run <root>] [--out DIR] [--library DIR] [--sd-map FILE] [--add name=DIR ...] [--repo-min-mb N] [--verify]"""
import argparse, csv, fnmatch, hashlib, json, os, shutil, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 30)
TAB = '\t'; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(HERE)
VERSION = 'export_package-1.0.0'; UNASSIGNED = 'UNASSIGNED'
REPO_MIN_MB = 50                # PROPOSAL (packaging only): from this size a file is listed for a repository deposit instead of copied
TABLE_EXT = ('.tsv', '.bed', '.gff3', '.out', '.sum', '.json', '.txt', '.md')
LISTS = ['EXPORT_MANIFEST.tsv', 'DATA_DICTIONARY.tsv', 'FIGURE_SOURCE_DATA.tsv', 'TEXT_NUMBERS.tsv', 'REPOSITORY_EXPORTS.tsv']
# ---- data dictionary: exact names first, then rules on the name; anything else is NOT_DESCRIBED (said aloud, never guessed)
DICT = {
    'genome': ('genome key of the SatChain config (one assembled haplotype / assembly)', ''), 'chrom': ('chromosome or scaffold name of the assembly', ''), 'start0': ('start, 0-based', 'bp'), 'end': ('end, exclusive (half-open interval)', 'bp'),
    'run_id': ('catalogue run of record (59_catalogue)', ''), 'array_id': ('array of the run (gap suffix removed)', ''), 'family': ('satDNA family of the definitions (local id)', ''), 'family_id': ('satDNA family of the class segments (local id)', ''),
    'kind': ('kind of the feature in the composition report (from evidence, never from unit length)', ''), 'table': ('block of the table (union / exclusive / layer / register ...)', ''), 'category': ('kind or layer of the row', ''),
    'features': ('number of features (counting unit in counting_unit or in the table note)', 'count'), 'bp': ('bp covered (coordinate union)', 'bp'), 'Mb': ('bp / 1e6', 'Mb'), 'bp_raw_summed': ('sum of the feature lengths, overlapping features counted each time', 'bp'),
    'bp_union': ('bp covered (coordinate union, each base once)', 'bp'), 'covered_nonN_bp': ('bp covered minus its bp on N', 'bp'), 'coverage_pct_nonN': ('covered_nonN_bp / non-N bp of the assembly (preferred denominator, decision CR3)', '%'),
    'pct_of_assembly': ('bp / assembly bp including N', '%'), 'pct_of_assembly_without_N': ('bp (N not removed from the numerator) / non-N assembly bp; kept for continuity, see coverage_pct_nonN', '%'), 'headline_denominator': ('name of the denominator of the preferred percentage', ''),
    'bp_overlapping_TE': ('bp of the row inside EDTA TE annotations (reported, never subtracted)', 'bp'), 'bp_overlapping_N': ('bp of the row on N', 'bp'), 'object_type': ('biological object type, from the layer and the copies, never from an evidence status (decision CR4)', ''),
    'category_cr4': ('the kind, with unresolved split into unclassified_tandem_repeat (tandem organisation established) and unresolved', ''), 'sequence_origin': ('sequence origin of the family in the catalogue (e.g. 5S-derived); a label, not a kind', ''),
    'class_5S': ('class of the 5S-bearing family (rdna5s_classify.py); a label, not a kind', ''), 'counting_unit': ('what one feature of the row is', ''), 'note': ('free text of the row', ''), 'name': ('register, category or label of the row', ''),
    'evidence_status': ('status in the vocabulary of evidence_status.py', ''), 'state': ('state of the row (OK / FLAG / INFO, or present / absent)', ''), 'check': ('name of the reconciliation check', ''), 'scope': ('level the row is about', ''), 'id': ('id of the object of the row', ''),
    'value': ('value of the check', ''), 'expected_or_bound': ('value it is compared with', ''), 'assignment_source': ('class_segments, or catalogue_run_family when no class segment with a family lies under the run', ''),
    'frac_run_nonN': ('non-N bp of the family in the run / non-N bp of the run', 'fraction'), 'frac_run_total': ('bp of the family in the run / bp of the run', 'fraction'), 'frac_of_family_union_in_run': ('bp of the family in the run / genome-wide union bp of the family', 'fraction'),
    'multi_label_bp': ('bp that carry two or more families', 'bp'), 'E_state': ('not_scanned (E layer absent) / no_E_detected / E_detected', ''), 'scan_power_status': ('whether the power of the E scan was validated for the row', ''), 'span_class': ('supported_module_span / candidate_module_span / recurring_junction', ''),
    'test_result': ('result of the module test as written by the E library', ''), 'reason_not_promoted': ('reason given by the module test for a span without support', ''), 'relation': ('relation of the nested feature to the family segments of the run', ''),
    'run_span_bp': ('span of the catalogue run (the array); never a gene-call span', 'bp'), 'span_basis': ('what the span of the row is', ''), 'sine_context': ('SINE context as given by the catalogue; NOT_TESTED when no test was made', ''),
}
RULES = (('_bp', 'base pairs (see the table header for the object)', 'bp'), ('pct_', 'percentage (denominator in the name or in headline_denominator)', '%'), ('_pct', 'percentage (denominator in the name or in the table header)', '%'), ('frac_', 'fraction', 'fraction'),
         ('n_', 'count', 'count'), ('_ids', 'ids, separated by ;', ''), ('_id', 'identifier', ''), ('_status', 'status as carried from its source table', ''), ('copies', 'number of copies', 'count'), ('_per_kb', 'per 1,000 non-N bp', 'per kb'),
         ('_median', 'median', ''), ('_min', 'minimum', ''), ('_max', 'maximum', ''), ('_spans', 'number of spans', 'count'), ('_tracts', 'number of tracts', 'count'), ('_composition', 'composition vector, id:value separated by ;', ''))


def norm(p): return str(p).replace('\\', '/')


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()


def rd(path):
    with open(path, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def wr(path, cols, rows, comments=()):
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c)).replace('\t', ' ').replace('\n', ' ') for c in cols) + '\n')


def header_rows(path):
    """(columns, data rows, comment lines) of a tab table; ([], lines, []) for another text file"""
    cols = None; n = 0; com = []
    with open(path, encoding='utf-8', errors='replace') as fh:
        for l in fh:
            if l.startswith('#'): com.append(l[1:].strip()); continue
            if cols is None: cols = l.rstrip('\n').split(TAB); continue
            if l.strip(): n += 1
    return cols or [], n, com


def describe(col):
    if col in DICT: return DICT[col][0], DICT[col][1], 'dictionary'
    for pat, text, unit in RULES:
        if (pat.endswith('_') and col.startswith(pat)) or (pat.startswith('_') and col.endswith(pat)) or pat == col or (pat == 'copies' and 'copies' in col): return text, unit, 'rule'
    return 'NOT_DESCRIBED', '', 'NOT_DESCRIBED'


def code_state():
    """(commit, dirty or not) of the repository; ('not a git checkout', '') when git is not available (read-only calls)"""
    try:
        c = subprocess.run(['git', '-C', REPO, 'rev-parse', 'HEAD'], capture_output=True, text=True, timeout=30).stdout.strip()
        d = subprocess.run(['git', '-C', REPO, 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True, timeout=60).stdout.strip()
        return (c or 'not a git checkout'), ('working tree has uncommitted changes' if d else 'clean')
    except Exception: return 'not a git checkout', ''


def sets_of(run, add):
    """[(set name, folder, {file: bytes} of its DONE.json or None, producer script md5)]"""
    out = []; p = os.path.join(run, 'satdna_report')
    def done(d):
        pj = os.path.join(d, 'DONE.json')
        if not os.path.exists(pj): return None, ''
        J = json.load(open(pj, encoding='utf-8')); files = {o['file']: o['bytes'] for o in J.get('outputs', [])} if 'outputs' in J else {f: None for f in J.get('files', [])}
        return files, J.get('script_md5', '') or (J.get('inputs_md5') or {}).get('code', '')
    if os.path.isdir(p): out.append(('satdna_report',) + (p,) + done(p))
    rf = os.path.join(run, 'run_family')
    for g in sorted(os.listdir(rf)) if os.path.isdir(rf) else []:
        if os.path.isdir(os.path.join(rf, g)): out.append((f'run_family/{g}', os.path.join(rf, g)) + done(os.path.join(rf, g)))
    if os.path.isdir(os.path.join(run, 'views')): out.append(('views', os.path.join(run, 'views'), None, ''))
    for x in add:
        if '=' not in x: sys.exit(f'!! --add {x}: expected name=<folder>')
        n, d = x.split('=', 1)
        if not os.path.isdir(d): sys.exit(f'!! --add {x}: no such folder')
        out.append((n, d) + done(d))
    return out


def numbers(M, out):
    """the numbers of the text, each from one cell of an exported table"""
    N = []; by = {r['export_id']: r for r in M}
    def cell(nid, eid, pick, col, unit, what):
        r = by.get(eid)
        if r is None: N.append(dict(number_id=nid, value='NOT_AVAILABLE', unit=unit, description=what, export_id=eid, reason='table not in the package')); return
        rows = [x for x in rd(r['source_path']) if pick(x)]
        if len(rows) != 1 or rows[0].get(col, '') == '': N.append(dict(number_id=nid, value='NOT_AVAILABLE', unit=unit, description=what, export_id=eid, column=col, source_md5=r['source_md5'], reason=f'{len(rows)} matching rows' if len(rows) != 1 else 'blank cell (input absent)')); return
        N.append(dict(number_id=nid, value=rows[0][col], unit=unit, description=what, export_id=eid, row_key=';'.join(f'{k}={rows[0][k]}' for k in ('table', 'category', 'kind', 'name', 'span_class', 'family_id') if rows[0].get(k)), column=col, source_md5=r['source_md5'], reason=''))
    def count(nid, eid, pick, unit, what):
        r = by.get(eid)
        if r is None: N.append(dict(number_id=nid, value='NOT_AVAILABLE', unit=unit, description=what, export_id=eid, reason='table not in the package')); return
        N.append(dict(number_id=nid, value=sum(1 for x in rd(r['source_path']) if pick(x)), unit=unit, description=what, export_id=eid, row_key='rows counted', column='', source_md5=r['source_md5'], reason=''))
    for G in sorted({r['file'].split('.satDNA.')[0] for r in M if r['set'] == 'satdna_report' and '.satDNA.' in r['file']}):
        s = f'satdna_report/{G}.satDNA.sum.tsv'; c = f'satdna_report/{G}.satDNA.counts.tsv'
        cell(f'{G}.assembly_bp', s, lambda x: (x['table'], x['category']) == ('genome', 'assembly'), 'bp', 'bp', 'assembly length including N')
        cell(f'{G}.assembly_nonN_bp', s, lambda x: (x['table'], x['category']) == ('genome', 'assembly_without_N'), 'bp', 'bp', 'assembly length without N (preferred denominator)')
        cell(f'{G}.assembly_N_bp', s, lambda x: (x['table'], x['category']) == ('genome', 'assembly_N'), 'bp', 'bp', 'N bases of the assembly')
        for k in ('all_categories', 'gene_array', 'monomer_satellite', 'compound_module', 'motif_tract', 'unresolved'):
            cell(f'{G}.union.{k}.covered_nonN_bp', s, lambda x, k=k: (x['table'], x['category']) == ('union', k), 'covered_nonN_bp', 'bp', f'{k}: bp covered off N (union; kinds overlap and do not add up)')
            cell(f'{G}.union.{k}.coverage_pct_nonN', s, lambda x, k=k: (x['table'], x['category']) == ('union', k), 'coverage_pct_nonN', '% of non-N bp', f'{k}: coverage of the non-N assembly')
            cell(f'{G}.union.{k}.pct_of_assembly', s, lambda x, k=k: (x['table'], x['category']) == ('union', k), 'pct_of_assembly', '% of assembly bp', f'{k}: coverage of the assembly including N (secondary denominator)')
        for n_ in ('E_element', 'compound_module_span_without_module_support'):
            cell(f'{G}.register.{n_}.features', c, lambda x, n_=n_: (x['table'], x['name']) == ('layer_register', n_), 'features', 'count', f'{n_}: features of the register (own register, in no category sum)')
            cell(f'{G}.register.{n_}.bp_union', c, lambda x, n_=n_: (x['table'], x['name']) == ('layer_register', n_), 'bp_union', 'bp', f'{n_}: bp covered')
    for G in sorted({r['set'].split('/', 1)[1] for r in M if r['set'].startswith('run_family/')}):
        count(f'{G}.runs', f'run_family/{G}/run_composition_summary.tsv', lambda x: True, 'count', 'catalogue runs (rows of the run table)')
        count(f'{G}.families_with_a_run', f'run_family/{G}/satDNA_by_run_summary.tsv', lambda x: True, 'count', 'satDNA families present in at least one run')
        count(f'{G}.runs_with_two_or_more_families', f'run_family/{G}/run_composition_summary.tsv', lambda x: int(x['n_families'] or 0) >= 2, 'count', 'runs that hold two or more families')
        count(f'{G}.runs_no_E_detected', f'run_family/{G}/satDNA_E_composition_by_locus.tsv', lambda x: x['E_state'] == 'no_E_detected', 'count', 'runs scanned without an E copy (not a validated absence)')
        for k in ('supported_module_span', 'candidate_module_span'):
            cell(f'{G}.{k}.spans', f'run_family/{G}/module_span_counts.tsv', lambda x, k=k: x['span_class'] == k, 'spans', 'count', f'{k}: number of spans')
            cell(f'{G}.{k}.bp_union', f'run_family/{G}/module_span_counts.tsv', lambda x, k=k: x['span_class'] == k, 'bp_union', 'bp', f'{k}: bp covered')
    wr(os.path.join(out, 'TEXT_NUMBERS.tsv'), ['number_id', 'value', 'unit', 'description', 'export_id', 'row_key', 'column', 'source_md5', 'reason'], N,
       ['numbers a text can quote: each value is one cell (or a row count) of an exported table, read by code; NOT_AVAILABLE = the cell is absent, with the reason; fixture or test trees give fixture numbers, never results'])
    return N


def figures(library, M, out):
    """figure id -> source-data table -> result tables, with checksums at render and now"""
    inv = os.path.join(library, '00_inventory') if library else ''; R = []
    if not inv or not os.path.exists(os.path.join(inv, 'figures_manifest.tsv')): wr(os.path.join(out, 'FIGURE_SOURCE_DATA.tsv'), ['figure_id', 'note'], [dict(figure_id='', note='no figure library given or found: no figure is linked')]); return R, 0
    man = {r['figure_id']: r for r in rd(os.path.join(inv, 'figures_manifest.tsv'))}; used = rd(os.path.join(inv, 'inputs_used.tsv')) if os.path.exists(os.path.join(inv, 'inputs_used.tsv')) else []; bysrc = {norm(os.path.abspath(r['source_path'])).lower(): r['export_id'] for r in M}
    os.makedirs(os.path.join(out, 'figure_source_data'), exist_ok=True); bad = 0
    for fid, m in man.items():
        if m['render_status'] != 'RENDERED': R.append(dict(figure_id=fid, figure_type=m['figure_type'], render_status=m['render_status'], link_state='NOT_RENDERED: no source data (a missing input is never drawn)')); continue
        sd = next((u for u in used if u['figure_id'] == fid and u['role'] == 'figure_source_data' and u['path'] == m['tsv_path']), None); ps = os.path.join(library, m['tsv_path']); now = md5(ps) if os.path.exists(ps) else ''
        sds = 'MISSING' if not now else ('NOT_REGISTERED' if sd is None else ('MATCH' if sd['md5'] == now else 'CHANGED_SINCE_RENDER')); nobs = header_rows(ps)[1] if now else ''
        if now: shutil.copyfile(ps, os.path.join(out, 'figure_source_data', fid + '.tsv'))
        res = [u for u in used if u['figure_id'] == fid and u['role'] != 'figure_source_data']
        for u in res or [dict(role='', path='', md5='')]:
            mn = md5(u['path']) if u['path'] and os.path.exists(u['path']) else ''; st = 'NO_RESULT_TABLE_REGISTERED' if not u['path'] else ('MISSING' if not mn else ('SAME_FROZEN_OUTPUT' if mn == u['md5'] else 'CHANGED_SINCE_RENDER'))
            bad += st != 'SAME_FROZEN_OUTPUT' or sds != 'MATCH'
            R.append(dict(figure_id=fid, figure_type=m['figure_type'], render_status=m['render_status'], scope=m['scope'], genome_ids=m['genome_ids'], source_data_table=m['tsv_path'], source_data_md5=now, source_data_state=sds, observation_rows=nobs,
                          source_data_copy=f'figure_source_data/{fid}.tsv' if now else '', result_table_role=u['role'], result_table=norm(u['path']), result_md5_at_render=u['md5'], result_md5_now=mn, link_state=st,
                          export_id_in_package=bysrc.get(norm(os.path.abspath(u['path'])).lower(), 'not in this package (another lane exports it)') if u['path'] else '', curation_status=m['curation_status']))
    wr(os.path.join(out, 'FIGURE_SOURCE_DATA.tsv'), ['figure_id', 'figure_type', 'render_status', 'scope', 'genome_ids', 'source_data_table', 'source_data_md5', 'source_data_state', 'observation_rows', 'source_data_copy', 'result_table_role', 'result_table',
                                                    'result_md5_at_render', 'result_md5_now', 'link_state', 'export_id_in_package', 'curation_status'], R,
       ['figure id -> its source-data table (the observations drawn, not a summary) -> each result table it was drawn from; SAME_FROZEN_OUTPUT = the result table has the md5 it had when the figure was drawn'])
    return R, bad


def verify(out):
    pj = os.path.join(out, 'PACKAGE_DONE.json')
    if not os.path.exists(pj): print(f'!! {pj} missing: the package was not finished'); return 1
    J = json.load(open(pj, encoding='utf-8')); bad = [f for f, m in J['lists'].items() if not os.path.exists(os.path.join(out, f)) or md5(os.path.join(out, f)) != m]; n = 0
    for r in rd(os.path.join(out, 'EXPORT_MANIFEST.tsv')):
        if r['exported_path']:
            n += 1; p = os.path.join(out, r['exported_path'])
            if not os.path.exists(p) or md5(p) != r['exported_md5'] or r['exported_md5'] != r['source_md5']: bad.append(r['export_id'])
    print(f'verify {norm(out)}: {len(J["lists"])} lists and {n} copies checked against their md5; differences: {len(bad)}' + (f' ({bad[:5]})' if bad else '')); return 1 if bad else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('run', 'out', 'library', 'sd-map'): ap.add_argument('--' + k, default='')
    ap.add_argument('--add', nargs='*', default=[]); ap.add_argument('--repo-min-mb', type=float, default=REPO_MIN_MB); ap.add_argument('--verify', action='store_true')
    a = ap.parse_args(argv)
    if not a.run:
        import sc5; a.run = sc5.run_root()
    run = norm(a.run); out = norm(a.out or f'{run}/export_package')
    if a.verify: sys.exit(verify(out))
    lib = a.library or (f'{run}/FIGURE_LIBRARY_v50' if os.path.isdir(f'{run}/FIGURE_LIBRARY_v50') else ''); sdp = a.sd_map or os.path.join(REPO, 'config', 'supplementary_data_ids.tsv')
    SD = [(r['export_id'].strip(), r['supplementary_data_id'].strip()) for r in rd(sdp) if r.get('export_id', '').strip()] if os.path.exists(sdp) else []
    S = sets_of(run, a.add)
    if not S: sys.exit(f'!! {run}: no result set found (satdna_report, run_family, views): nothing to package')
    os.makedirs(out, exist_ok=True)
    if os.path.exists(os.path.join(out, 'PACKAGE_DONE.json')): os.remove(os.path.join(out, 'PACKAGE_DONE.json'))
    commit, dirty = code_state(); cfg = {os.path.basename(p): md5(p) for p in (os.environ.get('SATCHAIN_SETTINGS') or os.path.join(REPO, 'config', 'settings.toml'), os.environ.get('SATCHAIN_CONFIG') or os.path.join(REPO, 'config', 'genomes.toml'), os.path.join(REPO, 'dag', 'stages.toml')) if os.path.exists(p)}
    M = []; DD = []; RE = []; warn = []; stale = []; used_sd = set(); lim = a.repo_min_mb * 1e6
    for name, folder, done, smd5 in S:
        if done is None: warn.append(f'{name}: no DONE.json: frozen_state NO_DONE_MARKER')
        for f in sorted(os.listdir(folder)):
            p = os.path.join(folder, f)
            if not os.path.isfile(p) or f == 'DONE.json' or f.endswith('.tmp') or not f.endswith(TABLE_EXT + ('.gz',)): continue
            size = os.path.getsize(p); eid = f'{name}/{f}'; m = md5(p)
            fz = 'NO_DONE_MARKER' if done is None else ('NOT_LISTED_IN_DONE' if f not in done else ('FROZEN' if done[f] in (None, size) else 'CHANGED_SINCE_DONE'))
            if fz in ('CHANGED_SINCE_DONE', 'NOT_LISTED_IN_DONE') and f not in ('sources.tsv', 'satdna_report_params.json'): stale.append(f'{eid}: {fz}')
            cols, nrow, com = header_rows(p) if f.endswith(('.tsv', '.bed')) else ([], '', [])
            hit = [(pat, sid) for pat, sid in SD if fnmatch.fnmatchcase(eid, pat)]; sid = hit[0][1] if hit else UNASSIGNED; used_sd |= {pat for pat, _ in hit}
            big = size >= lim; role = 'repository_export' if big else ('supplementary_export' if name == 'views' else 'canonical_result'); dst = '' if big else f'tables/{name}/{f}'
            if not big: os.makedirs(os.path.dirname(os.path.join(out, dst)), exist_ok=True); shutil.copyfile(p, os.path.join(out, dst))
            else: RE.append(dict(export_id=eid, supplementary_data_id=sid, source_path=norm(p), md5=m, bytes=size, note='not copied: listed for a repository deposit; no deposit is made or claimed here'))
            M.append(dict(export_id=eid, supplementary_data_id=sid, role=role, set=name, file=f, source_path=norm(p), source_md5=m, source_bytes=size, rows=nrow, frozen_state=fz, exported_path=dst, exported_md5=md5(os.path.join(out, dst)) if dst else '',
                          completeness='whole file: every row of the source, no filter (controls, negative results and blank cells of absent inputs included)', software_version=VERSION, code_commit=commit, code_state=dirty, producer_script_md5=smd5,
                          config_md5=';'.join(f'{k}:{v}' for k, v in sorted(cfg.items())), packaged=time.strftime('%Y-%m-%d')))
            if f.endswith('.tsv'):
                for c in cols: d, u, src = describe(c); DD.append(dict(export_id=eid, column=c, description=d, unit=u, description_source=src, table_notes=' | '.join(com)[:600] if c == cols[0] else ''))
    for pat, sid in SD:
        if pat not in used_sd: warn.append(f'supplementary data map: {pat} ({sid}) matches no exported file')
    wr(os.path.join(out, 'EXPORT_MANIFEST.tsv'), list(M[0]), M, [f'export package of {run}; {VERSION}; code commit {commit} ({dirty}); supplementary_data_id from {norm(sdp) if SD else "(no map given)"}: an id is never created here; no deposit is made or claimed'])
    wr(os.path.join(out, 'DATA_DICTIONARY.tsv'), ['export_id', 'column', 'description', 'unit', 'description_source', 'table_notes'], DD, ['every column of every exported table; description_source dictionary = written for this column, rule = from the form of its name, NOT_DESCRIBED = to write'])
    wr(os.path.join(out, 'REPOSITORY_EXPORTS.tsv'), ['export_id', 'supplementary_data_id', 'source_path', 'md5', 'bytes', 'note'], RE, [f'files of at least {a.repo_min_mb} MB: for a repository; NOT deposited by this script'])
    N = numbers(M, out); F, fbad = figures(lib, M, out); nd = sum(1 for r in DD if r['description_source'] == 'NOT_DESCRIBED')
    with open(os.path.join(out, 'README_PACKAGE.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f'# SatChain export package\n\nMade by code/export_package.py ({VERSION}) on {time.strftime("%Y-%m-%d")} from the run tree `{run}`; code commit {commit} ({dirty}).\n\n'
                 f'- `EXPORT_MANIFEST.tsv`: {len(M)} files of {len(S)} result sets, each whole, with source and copy md5.\n- `DATA_DICTIONARY.tsv`: {len(DD)} columns ({nd} not described yet).\n'
                 f'- `FIGURE_SOURCE_DATA.tsv`: {len({r["figure_id"] for r in F})} figures of the figure library linked to their source data and result tables.\n- `TEXT_NUMBERS.tsv`: {len(N)} numbers read from the exported tables.\n'
                 f'- `REPOSITORY_EXPORTS.tsv`: {len(RE)} large files listed for a repository.\n\nNothing here was typed by hand. No deposit has been made. Supplementary Data ids are those of the map `{norm(sdp)}`; '
                 f'{sum(1 for r in M if r["supplementary_data_id"] == UNASSIGNED)} files are UNASSIGNED.\n')
    for w in warn: print('WARNING ' + w, flush=True)
    for s_ in stale: print('STALE ' + s_, flush=True)
    if stale:
        print(f'!! {len(stale)} file(s) changed since the DONE.json of their set, or not listed in it: the package is NOT finished (no PACKAGE_DONE.json). Run the stage again, then package.'); sys.exit(1)
    with open(os.path.join(out, 'PACKAGE_DONE.json'), 'w', encoding='utf-8') as fh: json.dump(dict(stage='export_package', version=VERSION, finished=time.strftime('%Y-%m-%d %H:%M:%S'), run=run, code_commit=commit, code_state=dirty, lists={f: md5(os.path.join(out, f)) for f in LISTS},
                                                                                                files=len(M), figures_not_on_the_same_frozen_output=fbad, columns_not_described=nd, deposit='none made, none claimed'), fh, indent=1)
    print(f'-> {out}: {len(M)} files ({len(RE)} for a repository), {len(DD)} columns ({nd} NOT_DESCRIBED), {len(N)} text numbers ({sum(1 for r in N if r["value"] == "NOT_AVAILABLE")} NOT_AVAILABLE), '
          f'{len({r["figure_id"] for r in F})} figures linked ({fbad} links not on the same frozen output); supplementary data ids assigned {sum(1 for r in M if r["supplementary_data_id"] != UNASSIGNED)}, UNASSIGNED {sum(1 for r in M if r["supplementary_data_id"] == UNASSIGNED)}', flush=True)


if __name__ == '__main__':
    main()
