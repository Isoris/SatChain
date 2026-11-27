"""inventory.py (read-only on all source folders): every satellite-pipeline script of every version, PLACED in a stage, marked
analysis or figure, with its wiring state. Placement is by rules on file name, folder and header; it says where a script belongs,
not that it is connected to anything.
Writes <lane>/scripts_data.js (read by satchain_pipeline_map.html) and <lane>/RESULTS/SCRIPT_INVENTORY.tsv.
usage: python -I inventory.py            (walks the folders, about 3 min)
       python -I inventory.py a.pkl b.pkl  (reuse walk caches of (path, dir, name, text))"""
import ast, collections, csv, hashlib, io, json, os, pickle, re, sys

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOTS = ['F:/data/satellite_FISH', 'F:/data/SatChain_classify', 'F:/data/SatChain', 'C:/satchain_v4.9b_2026-11-22/code',
         'F:/data/SatChain_worklanes_2026-11-09', 'F:/data/manuscript_ready/_repetitive', 'D:/TE_joint_library_2026-11-23']
SKIP = {'__pycache__', 'node_modules', '.git', 'out', 'tmp', 'site-packages', '.state', 'png', 'pipeline_map_2026-11-25'}


def walk():
    rows = []
    for root in ROOTS:
        for d, dirs, fs in os.walk(root):
            dirs[:] = [x for x in dirs if x not in SKIP]
            for f in fs:
                if f.endswith(('.py', '.sh', '.R', '.ps1')):
                    p = d.replace('\\', '/') + '/' + f
                    try:
                        if os.path.getsize(p) <= 2_000_000:
                            rows.append((p, d.replace('\\', '/'), f, open(p, encoding='utf-8', errors='replace').read()))
                    except OSError:
                        pass
    return rows


def version(path):
    for pat, v in (('SatChain_classify/', 'repo (current)'), ('satchain_v4.9b', 'v4.9b'), ('satchain_v4.9_', 'v4.9'),
                   ('satchain_v4.8', 'v4.8'), ('satchain_v4.7', 'v4.7'), ('scripts_v46', 'v4.6'), ('runs_of_record_v4.6', 'v4.6'),
                   ('share_v4.6', 'v4.6'), ('v4.5', 'v4.5'), ('v4_5', 'v4.5'), ('v452', 'v4.5'), ('v453', 'v4.5'),
                   ('/SatChain/', 'older repo copy'), ('_repetitive', 'manuscript'), ('worklanes', 'worklanes')):
        if pat in path:
            return v
    return 'other lane'


CORE = re.compile(r'(SatChain_classify/(satchain|workflow|tests|figures|benchmarks)|SatChain/(satchain|workflow|tests|figures|benchmarks)|'
                  r'pipeline_v4_5_fixed|scripts_v46|satchain_v4\.[789][^/]*/code|staged_scripts|v4_5_CONSOLIDATED)')
RANK = ['repo (current)', 'v4.9b', 'v4.9', 'v4.8', 'v4.7', 'v4.6', 'v4.5', 'older repo copy', 'other lane', 'worklanes', 'manuscript']

S = [  # id, path colour, title
    ('drv', 't', 'Chain drivers and gates'),
    ('cand', 't', '1. Candidate arrays: TRF, periodicity scan, array definition'),
    ('s03', 't', '2. Step 03: monomer copies and units'),
    ('fam', 't', '3. Families, subfamilies, letters, names'),
    ('runs', 't', '4. Copies to runs, segmentation, topology, boundaries (56, 53, 53b, 61)'),
    ('cat', 't', '5. Catalogue, gene arrays, unit content, classes'),
    ('hor', 's', '6. Higher-order repeats and monomer order (not in the current chain)'),
    ('lib', 't', '7. Library, export, IGV, sharing, FISH probes'),
    ('te', 's', '8. TE, RTE, interruptions, genomic context'),
    ('arch', 's', '9. Array architecture and levels'),
    ('small', 'm', '10. Micro / mini repeats, compounds, E elements'),
    ('multi', 'j', '11. Recurrence, similarity, supermatrix, validation, multiscale'),
    ('chrom', 's', '12. Chromosome context: centromere, telomere, rDNA, ideograms'),
    ('evol', 'j', '13. Evolution and comparison between genomes'),
    ('qc', 'j', '14. Version comparison, audits, benchmarks, tests'),
    ('sc', 'j', '15. v4.8 study lanes SC-01 to SC-14'),
    ('util', 'x', 'Shared helpers and libraries'),
    ('ms', 'x', 'Manuscript-side repeat work (outside the chain)'),
    ('none', 'x', 'Not placed yet')]

# rules: (stage, regex on lower-case file name). First match wins.
NAME_RULES = [
    ('drv', r'^(run_all|run_chain|run_definitions|run_after|run_architecture|run_fresh|launch_all|run_satchain|gates_|preflight|wsl_(03|famnew|stop)|memguard|run_v4)'),
    ('qc', r'(^test_|_test\.py$|selftest|audit|benchmark|^compare|crosswalk|regenerate_numbers|numbers|chk\d|^check|_check|verify|validate_v|reproduc|^sim\d|repro|sweep53|cutoff|cut_curve|cut_shift|combo_test|famtest|synteny_test)'),
    ('hor', r'(hor(_|\.|s_|\d)|_hor|higher_order|symbolic_string|monomer_compression|monomer_community|monomer_graph|neighbour|junction_phase|module_order|copied_block|multi_family_units|compound_element_order|transition)'),
    ('small', r'(compound|^c4_|^e_survey|interruptions?_|sequence_interrupt|underdetected|^epm_|^eh_|^ehmm|^eg_|^emsa|element|^e1_|entropy|^acn|^micro|minisat|^lm_|^h2_|^h4_)'),
    ('arch', r'(^array_(architecture|axes|levels|profiles|variability|versions|miga|paint|behaviour|array)|^arch|levels_gallery|architecture_gallery|build_levels|53b_|plot53b|plot53_topology|context_layer|^int_|end_view|end_groups|family_array_view|^p[1-9]_|feature_association)'),
    ('multi', r'(^mp0|^sv0|^mst_|supermatrix|^sm0|ladder|recurrence|mssp|runpair|^rp0|multiscale|domain_test|thursday|^22_|^23b?_|^21b?_|^38_|^24_|^17_|kmer_fanout|markov_profile)'),
    ('chrom', r'(centro|cen_arm|cenpb|^eba_|telomer|^11_|^10_make_ideo|ideogram|chromosome_satellite|karyo|rdna|45s|^26_)'),
    ('evol', r'(mutation|lineage|outgroup|cross_species|crossspecies|ortholog|^39_|synten|^loss_|tree|dating|divergence|k2p)'),
    ('te', r'(^te_|_te_|te_layer|^rte|ltr|line_|insert|interrupt|^59c|^59e|^54|^09_repeat|^28_|overlay|origin_paint|tsd|junction|gene_overlap|^55b)'),
    ('lib', r'(export|library_release|igv|^13b?_|^12_scaffold|^27_|fish|probe|primer|share|handoff|package|zip|satchain_export|library_pair|53c_library|^42_|docx|xlsx)'),
    ('cand', r'(^00_env|^01_trf|^02_|^29_seed|^35_array_def|^57_|^58|^07_qc|^32_param|^33_profile|^20b?_|^40|^47_|period_|periodicity|tandem_scan|length_?first_sweep|detector)'),
    ('runs', r'(^56|val56|path_hmm|chains\.py|^53|plot53|^61|boundar|^63|^64|segmentation|gapcut_runs|gaps\.py|run_axis|gap_zoom)'),
    ('s03', r'(^03|kmer_rescue|v49_fixes|unit_reduction|decompos|^25_|^36_|monomer_copies|^31_|msa_|phase|unit_start|tiled|copy_variants|dedup|edge_fix|stringdecom)'),
    ('fam', r'(^04|famnew|famcirc|denovo|family|famcut|^37_|^34_|^55|^59d|^59f|^59h|^05_|^06b|letter|stable_names|lengthfirst|subfam|names|nomencl|naming|cluster|^19_|^15_compare|^16_)'),
    ('cat', r'(^59|^60|runs_of_record|classify_rules|catalogue|catalog|gene_array|^18_|^41_|^65|unit_content|object_profile|expansion)'),
    ('util', r'(common|^lib|lib\.py$|utils|satutils|faidx|satpaths|^io\.py|^seq\.py|^paint\.py|^plot\.py|positions|trees\.py|versions\.py|style|bigfont|readable|helpers|__init__|_lib\.py$|_core\.py$)'),
]
FOLDER_RULES = [('qc', r'satchain_v4\.7'), ('cat', r'(runs_of_record|draft)'), ('qc', r'(/wsl$|/fix[BD]|test03|pilot|/review|step03_review)'), ('fam', r'(run/gdefs)'), ('te', r'(step54|transcription60)'),
                ('runs', r'(step53|design/audit)'), ('util', r'(/docs(/|$))'), ('te', r'(RTE_LINE|TE_bridge|TE_lineage|LTR_|TE_identity|TE_joint)'), ('chrom', r'(centromere|rDNA)'),
                ('lib', r'(FISH|primer_design)'), ('qc', r'(audit_code|naming_audit|/tests)'), ('small', r'(compounds_|e_survey|extras/E_|underdetected|unknown_interrupt|integration_microAC)'),
                ('multi', r'(supermatrix|mssp|runpair|multiscale|hypotheses)'), ('s03', r'(node_profiles|kmer_library)'), ('hor', r'(motif_analysis|motif_views)'),
                ('lib', r'(paper_figures|run_scripts)'), ('evol', r'(outgroup)')]

FIG_NAME = re.compile(r'(^fig|_fig|figure|plot|gallery|ideogram|draw|render|montage|panel|slide|deck|viz|_view|view_|paint|heatmap|alluvial|dotplot|artifact|_page|page_|html|poster|\.r$)', re.I)
PLOT = re.compile(r'(savefig|PdfPages|ggsave|ImageDraw|plt\.|<svg|\.to_html)')
TABLE = re.compile(r'(to_csv|\.tsv|write_table|\.bed|writerow|json\.dump|\.fa[\'"])')
DRAWS = re.compile(r'(savefig|PdfPages|ggsave|ImageDraw|<svg)')


def first_sentence(s, name):
    doc = ''
    if name.endswith('.py'):
        try:
            doc = ast.get_docstring(ast.parse(s)) or ''
        except (SyntaxError, ValueError):
            pass
    if not doc:
        lines = []
        for l in s.split('\n')[:30]:
            if l.startswith('#!'):
                continue
            if l.startswith('#'):
                lines.append(l.lstrip("#'= ").strip())
            elif lines:
                break
        doc = '\n'.join(lines)
    doc = ' '.join(doc.strip().split('\n\n')[0].split())
    doc = re.sub(r'^' + re.escape(os.path.splitext(name)[0]) + r'(\.py|\.sh|\.R)?\s*', '', doc)
    doc = re.sub(r'^\((?:[^()]|\([^()]*\))*\)\s*', '', doc)
    doc = re.sub(r'^[\s:;,\-.=—]+', '', doc)
    m = re.search(r'(?<=[a-z0-9\)])\.\s', doc)
    if m and m.start() > 30:
        doc = doc[:m.start()]
    return doc if len(doc) <= 200 else doc[:200].rsplit(' ', 1)[0] + ' …'


def strip_code(s, name):
    if name.endswith('.py'):
        s = re.sub(r'"""[\s\S]*?"""', '', s)
        return re.sub(r'(?m)^\s*#.*$', '', s)
    return re.sub(r'(?m)(^|\s)#.*$', '', s)


OVERRIDE = [('arch', r'^(07b_|array_motif_view)'), ('runs', r'^(48_|51_|run48|run50|run51|run_signal|test50|diag_|make_signal|make_tile|run_tiles|make_kmer)'),
            ('fam', r'^(allvsall|make_reasons|build_new03)'), ('lib', r'^(build_galleries|build_lite|build_sessions|build_plots|build_guide|extract_examples|make_comparative|split_genome|run_plots)'),
            ('qc', r'^(review\d|g2_closure|all_env|tool_versions|which_tools|fix_verdict|build_report|ckpt)'), ('cat', r'^(coding_repeats|ncrna_overlap)'), ('arch', r'^(ed_levels|levels_figure)'),
            ('evol', r'^(popstats_per)'),
            ('qc', r'^(inspect_|pilot_regression|pilot_figure|positional_pilot|patch_|kmer_separation_sweep|val58)'), ('fam', r'^(gallery_one_to_one|build_library|curate_spacers|region_representation)'),
            ('arch', r'^(ppa_|plot63)'), ('evol', r'^(garsat04|genome_divmap|cross_divmap|substitution_spectrum)'), ('s03', r'^(residual|subunit_view|split_effect|kmer_homogeneity|double_fa)'),
            ('drv', r'^(satchain\.py|fig_execution_order)'), ('util', r'^(palette_|plot_sweep|assembly_flags)')]


def place(name, path):
    n = name.lower()
    if '_repetitive' in path:
        return 'ms'
    if re.search(r'results/SC-\d\d', path):
        return 'sc'
    for stage, rx in OVERRIDE:
        if re.search(rx, n):
            return stage
    for stage, rx in NAME_RULES:
        if re.search(rx, n):
            return stage
    for stage, rx in [('evol', r'between_species|sat_chrom_specific|rot_ident')]:
        if re.search(rx, n):
            return stage
    short = path.replace('satellite_FISH/', '')                      # 'FISH' in the parent folder name is not the FISH-probe rule
    for stage, rx in FOLDER_RULES:
        if re.search(rx, short, re.I):
            return stage
    return 'none'


_LAB = 'v4.5 label-based screen; its calls failed the v4.5 sequence check (47). Not wired.'
_ORD = 'Monomer-order analysis; not part of the HOR call.'
ROLE = {'run_hor.sh': 'Prototype HOR step, not in the codebase.', 'hor01_runs.py': 'Prototype HOR step 1, not in the codebase.',
        'hor02_lag_mine.py': 'Prototype HOR steps 2 and 3, not in the codebase.', 'hor03_merge.py': 'Prototype HOR table, not in the codebase.', 'hor_test_planted.py': 'Planted-case test of the prototype HOR step.',
        '62_hor_detect.py': 'HOR by lag identity; not run by the current chain.', '65_hor_mining.py': 'HOR pattern mining; not run by the current chain.',
        '05_array_symbolic_strings.py': _LAB, '06_hor_candidates.py': _LAB, '30_hor_ngram.py': _LAB,
        '47_hor_lag_validation.py': 'v4.5 sequence check of the label calls; its role is now 62. Not wired.',
        **{n: _ORD for n in ('19_monomer_compression.py', '34_family_monomer_graph.py', '40b_make_anchor_pairs.py', '40c_anchor_blocks.py', 'copied_block.py', 'junction_phase.py',
                             'loss_test_hor.py', 'module_order.py', 'monomer_community_graph.py', 'multi_family_units.py', 'neighbour_similarity.py')}}


def main():
    rows = []
    if len(sys.argv) > 1:
        for p in sys.argv[1:]:
            rows += pickle.load(open(p, 'rb'))
    else:
        rows = walk()
    seen, uniq = set(), []
    for r in rows:
        if r[0] not in seen and '/pipeline_map_2026-11-25' not in r[0]:
            seen.add(r[0]); uniq.append(r)
    core_names = {f for p, d, f, s in uniq if CORE.search(p)}
    core_md5 = {hashlib.md5(s.encode()).hexdigest(): f for p, d, f, s in uniq if CORE.search(p)}
    GENERIC = {'common.py', 'lib.py', 'lib2.py', 'config.py', 'utils.py', '__init__.py', 'run_all.sh', 'run.sh'}
    K = collections.defaultdict(list)
    first_folder = {}                                               # identical copies in several lane folders = one entry
    uniq.sort(key=lambda r: (RANK.index(version(r[0])), r[0]))
    for p, d, f, s in uniq:
        h = hashlib.md5(s.encode()).hexdigest()
        if CORE.search(p) or core_md5.get(h) == f:
            key = (f, '')
        else:
            top = re.sub(r'^[A-Z]:/(data/)?', '', d)
            top = re.sub(r'^(satellite_FISH/|manuscript_ready/)', '', top)
            top = re.sub(r'/code(/.*)?$', '', top)
            if f in core_names and f not in GENERIC:
                key = (f, '')
            else:
                key = first_folder.setdefault((f, h), (f, top))
        K[key].append((p, s, h))
    E = []
    for (f, folder), copies in K.items():
        copies.sort(key=lambda c: (RANK.index(version(c[0])), c[0]))
        p, s, h = copies[0]
        vers = sorted({version(c[0]) for c in copies}, key=RANK.index)
        code = strip_code(s, f)
        E.append(dict(name=f, folder=folder, path=p, src=s, code=code, vers=vers, ncopies=len(copies), ndiff=len({c[2] for c in copies}),
                      mentions=set(re.findall(r'[\w\-]+\.(?:py|sh|R)\b', code)),
                      imports={m.split('.')[-1] for m in re.findall(r'(?m)^\s*(?:from|import)\s+([\w.]+)', code)}))
    byname = collections.defaultdict(list)
    for e in E:
        byname[e['name']].append(e)
    # wiring: roots = current chain drivers; closure over mentions (drivers) and imports
    CUR = ('run_all_v49.sh', 'run_chain_fresh.sh', 'run_definitions.sh', 'run_after_chain.sh', 'run_architecture.sh', 'wsl_famnew.sh', 'wsl_03_v49b.sh')
    roots = [e for e in E if e['name'] in CUR and not e['folder']]
    chain, todo = set(), list(roots)
    mods = {os.path.splitext(e['name'])[0]: e for e in E if e['name'].endswith('.py') and not e['folder']}
    while todo:
        e = todo.pop()
        if id(e) in chain:
            continue
        chain.add(id(e))
        nxt = [x for m in e['mentions'] for x in byname.get(m, []) if not x['folder']] if e['name'] in CUR or e['name'].endswith('.sh') else []
        nxt += [mods[m] for m in e['imports'] if m in mods]
        if re.search(r'denovo_graph', e['code']) and e['name'] == 'run_definitions.sh':
            nxt += [mods['denovo_graph']] if 'denovo_graph' in mods else []
        todo += [x for x in nxt if id(x) not in chain]
    called = collections.defaultdict(set)
    for e in E:
        for m in e['mentions']:
            for x in byname.get(m, []):
                if x is not e and (not x['folder'] or x['folder'] == e['folder']):
                    called[id(x)].add(e['name'])
        if e['name'].endswith('.py'):
            for m in e['imports']:
                for x in byname.get(m + '.py', []):
                    if x is not e and (not x['folder'] or x['folder'] == e['folder']):
                        called[id(x)].add(e['name'])
    out = []
    for e in E:
        s, f = e['src'], e['name']
        stage = place(f, e['path'])
        draws = bool(DRAWS.search(e['code']))
        figure = bool(FIG_NAME.search(f)) or (bool(PLOT.search(e['code'])) and not TABLE.search(e['code'])) or '/figures' in e['path']
        if stage in ('drv',) or f.endswith(('.sh', '.ps1')):
            figure = bool(FIG_NAME.search(f))
        current = any(v in ('repo (current)', 'v4.9b', 'v4.9') for v in e['vers']) or id(e) in chain
        by = sorted(called.get(id(e), set()))
        if id(e) in chain:
            wire = 'chain'
        elif any(b.endswith(('.sh', '.ps1')) for b in by):
            wire = 'driver'
        elif by:
            wire = 'module'
        else:
            wire = 'free'
        if not current and stage != 'ms' and version(e['path']) != 'other lane':
            age = 'earlier'
        else:
            age = 'current'
        out.append(dict(n=f, f=e['folder'], s=stage, k='fig' if figure else 'ana', d=1 if (draws and not figure) else 0,
                        w=wire, a=age, v=e['vers'], c=e['ncopies'], u=e['ndiff'], by=by[:8],
                        g=1 if re.search(r'detgaps|gaps_bed', e['code']) else 0,
                        x=(ROLE[f] + ' ' if f in ROLE and (not e['folder'] or 'hor_stage' in e['folder']) else '') + first_sentence(s, f), p=e['path'], t=1 if re.search(r'(^test_|_test\.py$|selftest)', f) else 0))
    num = lambda n: (0, int(m.group(1)), m.group(2), n) if (m := re.match(r'^(\d+)([a-z]?)', n)) else (1, 0, '', n.lower())
    out.sort(key=lambda r: ([x[0] for x in S].index(r['s']), r['k'], num(r['n']), r['f']))
    with io.open(LANE + '/scripts_data.js', 'w', encoding='utf-8') as o:       # loaded by satchain_pipeline_map.html
        o.write('window.SC_DATA=' + json.dumps(dict(date='2026-11-25', stages=S, scripts=out), ensure_ascii=False, separators=(',\n', ':')) + ';\n')
    os.makedirs(LANE + '/RESULTS', exist_ok=True)
    with io.open(LANE + '/RESULTS/SCRIPT_INVENTORY.tsv', 'w', encoding='utf-8', newline='') as o:
        w = csv.writer(o, delimiter='\t', lineterminator='\n')
        title = {a: c for a, b, c in S}
        w.writerow(['stage', 'kind', 'script', 'lane_folder', 'wiring', 'age', 'versions', 'copies', 'different_contents', 'called_or_imported_by', 'names_gap_bed', 'description', 'newest_path'])
        for r in out:
            w.writerow([title[r['s']], 'figure' if r['k'] == 'fig' else 'analysis', r['n'], r['f'], r['w'], r['a'], ';'.join(r['v']), r['c'], r['u'], ';'.join(r['by']), r['g'], r['x'], r['p']])
    C = collections.Counter((r['s'], r['k']) for r in out)
    print('files', len(uniq), '-> entries', len(out))
    for a, b, c in S:
        print(f'{c}: analysis {C[(a, "ana")]}, figure {C[(a, "fig")]}')
    print('wiring', dict(collections.Counter(r['w'] for r in out)), '| age', dict(collections.Counter(r['a'] for r in out)))


if __name__ == '__main__':
    main()
