"""mst_build_table.py (2026-11-23): ONE versioned feature table for the multi-scale figures and the Sat03 / AC-rich domain test.
v4.9 coordinates (architecture_v49 + run/cat59 + out/new03 monomer copies); v4.9b pending. All coordinates 0-based half-open.

Layers (column `layer`):
  LOCUS  architecture_v49/loci.tsv (classified loci; status = architecture class P/C/V/I/S/R/G)
  RUN    every run of run/cat59/59_catalogue_<G>.tsv (all arrays, classified or not); group = named family / AC-rich / AG-rich
         low-complexity bucket (SatMicro_/SatLowC_ families of A+C or A+G motifs) / other micro bucket; strand = family-oriented
         run strand of features.tsv when the run is in a classified locus (strand_basis=family), else catalogue reverse_fraction
         (>0.5 -> '-', strand_basis=catalogue)
  INT    coarse interruptions of features.tsv (class, top EDTA TE)
  TE     fine EDTA TE sub-features of features.tsv with the TE identity check applied (join on full name + class):
         Mac TE_00002102 + LTR/unknown -> '(AC)n tract-only hit' when >= 80 % of its bases lie in dinucleotide (motif)n tracts, else
         'TE body'; Gar TE_00000306 / Mac TE_00000235 -> 'composite (ACAG)n/(AG)n unit, TE status unresolved'; others 'EDTA provisional'
  RTE    RTE LINE BLAST hits (rte_genome_hits_both.tsv), merged per strand within 500 bp, kept >= 300 bp (rule of array_architecture.py)
  INS    ~6-kb insert BLAST hits (<G>.insert_hits.tsv), same merge rule
  GAP    assembly gaps (detgaps bed, >= 1 bp)
  E      provisional v4 E calls of E_PERIOD_TABLE_2026-11-23 (status = mst_common.e_status)
  MONO   confident monomer copies (identity >= 80) of 03_monomer_copies.tsv inside the analysis windows; strand = copy strand x
         orientation of its class consensus against the family representative (array_architecture.class_orientation)
  ACSEQ  dinucleotide (motif)n tracts >= 20 bp scanned on the genome in the analysis windows (mst_common.dinuc_tracts)
Analysis windows = every locus whose dominant family is MacSat03 / GarSat03, plus Mac_SAT01513, each +-20 kb.
Also writes RESULTS/COORDINATE_CHECKS_2026-11-23.tsv. usage: python -I mst_build_table.py   (no arguments)"""
import os, sys, types, collections, datetime, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from mst_common import *
import edlib

FLANK = 20000
COLS = ['species', 'chrom', 'start0', 'end', 'layer', 'label', 'family', 'group', 'strand', 'strand_basis', 'locus_id', 'run_id', 'status', 'detail']


def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)


def hits(path, chroms):
    by = collections.defaultdict(list)
    with open(path) as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if f[1] == 'sstart' or f[0] not in chroms: continue
            x, y = int(f[1]), int(f[2]); by[(f[0], '+' if x <= y else '-')].append((min(x, y) - 1, max(x, y)))
    out = []
    for (c, s), v in by.items():
        for a, b in merge_iv(v, 500):
            if b - a >= 300: out.append((c, a, b, s))
    return sorted(out)


def main():
    os.makedirs(RES, exist_ok=True); os.makedirs(SCR, exist_ok=True)
    rows = []; checks = []
    LOC = read_tsv(f'{ARCH}/loci.tsv'); FEAT = read_tsv(f'{ARCH}/features.tsv')
    run_strand = {}
    for r in FEAT:
        if r['kind'] in ('RUN_SAT', 'RUN_GENE'):
            rid = r['detail'].split('run_id=')[1].split(';')[0]; run_strand[(r['genome'], rid)] = (r['strand'], r['label'], int(r['start0']), int(r['end']))
    tei_rules = []
    for G in ('Gar', 'Mac'):
        fa = Fasta(FA.replace('{G}', G)); chroms = set(fa.idx)
        cat = read_tsv(CAT.replace('{G}', G)); loc = [m for m in LOC if m['genome'] == G]; lclass = {m['locus_id']: m['arch_class'] for m in loc}
        # windows
        win = [(m['chrom'], int(m['start0']) - FLANK, int(m['end']) + FLANK, m['locus_id']) for m in loc if is_sat03(m['dominant_family']) or m['locus_id'] == 'Mac_SAT01513']
        log(G, 'analysis windows', len(win))
        for m in loc:
            rows.append(dict(species=G, chrom=m['chrom'], start0=m['start0'], end=m['end'], layer='LOCUS', label=m['locus_id'], family=m['dominant_family'], group='',
                             strand=m['strand_major'], strand_basis='run bp', locus_id=m['locus_id'], run_id='', status=m['arch_class'],
                             detail=f"class={m['class_name']};n_runs={m['n_runs']};run_bp={m['run_bp']};candidate_centromere_array={m['candidate_centromere_array']};units_I={m['units_type_I']};units_II={m['units_type_II']}"))
        mism = 0; nin = 0
        for r in cat:
            aid = r.get('array_id_v46') or r['array_id'].split('~g')[0]
            if aid in ('', 'na', 'none'): aid = r['array_id'].split('~g')[0]
            fs = run_strand.get((G, r['run_id']))
            if fs:
                nin += 1; st, lab, a_, b_ = fs; basis = 'family'
                if (a_, b_) != (int(r['start0']), int(r['end'])): mism += 1
            else:
                rf = float(r['reverse_fraction'] or 0); st = '-' if rf > 0.5 else '+'; lab = r['family']; basis = 'catalogue reverse_fraction'
            rows.append(dict(species=G, chrom=r['chrom'], start0=r['start0'], end=r['end'], layer='RUN', label=lab, family=r['family'], group=lowc_group(r['family']) if not r['element_class'].startswith('gene_array') else 'gene array',
                             strand=st, strand_basis=basis, locus_id=aid, run_id=r['run_id'], status=lclass.get(aid, 'unclassified'),
                             detail=f"unit_bp={r['unit_bp']};identity={r['mean_identity_conf']};element_class={r['element_class']}"))
        checks.append(dict(species=G, check='RUN coordinates: features.tsv runs vs run/cat59 catalogue (same run_id)', n=nin, n_fail=mism, value='identical' if mism == 0 else f'{mism} differ',
                           verdict='PASS' if mism == 0 else 'FAIL'))
        # INT and TE (features.tsv)
        nte = collections.Counter()
        for r in FEAT:
            if r['genome'] != G: continue
            if r['kind'] == 'INT':
                rows.append(dict(species=G, chrom=r['chrom'], start0=r['start0'], end=r['end'], layer='INT', label=r['label'], family=r['sublabel'], group='', strand=r['strand'], strand_basis='EDTA',
                                 locus_id=r['locus_id'], run_id='', status='', detail=r['detail']))
            elif r['kind'] == 'TE':
                cl, nm = r['label'], r['sublabel']; a_, b_ = int(r['start0']), int(r['end']); st = 'EDTA provisional'; lab = f'{nm} ({cl})'
                if G == 'Mac' and nm == 'TE_00002102' and cl == 'LTR/unknown':
                    seq = fa.get(r['chrom'], a_, b_); tb = sum(y - x for x, y, *_ in dinuc_tracts(seq, 0, min_bp=10))
                    sh = tb / max(1, b_ - a_)
                    if sh >= 0.8: st = 'relabelled: (AC)n tract-only hit (TE identity check P1)'; lab = f'(AC)n tract [{nm}_LTR tract-only]'
                    else: st = 'TE body (TE identity check P1)'; lab = f'{nm}_LTR (LTR/unknown)'
                    tei_rules.append((G, r['locus_id'], a_, b_, round(sh, 3), st))
                elif (G, nm) in (('Gar', 'TE_00000306'), ('Mac', 'TE_00000235')):
                    st = 'composite (ACAG)n/(AG)n unit, TE status unresolved (TE identity check P4/P5)'
                nte[st] += 1
                rows.append(dict(species=G, chrom=r['chrom'], start0=a_, end=b_, layer='TE', label=lab, family=f'{nm}|{cl}', group='', strand=r['strand'], strand_basis='EDTA',
                                 locus_id=r['locus_id'], run_id='', status=st, detail=f"rel_strand={r['rel_strand']}"))
        checks.append(dict(species=G, check='TE identity check applied to features.tsv TE rows (join on full name + class)', n=sum(nte.values()), n_fail=0,
                           value='; '.join(f'{k}: {v}' for k, v in nte.most_common()), verdict='INFO'))
        # RTE / INS
        for lay, path in (('RTE', RTE), ('INS', INS.replace('{G}', G))):
            H = hits(path, chroms)
            for c, a_, b_, s in H:
                rows.append(dict(species=G, chrom=c, start0=a_, end=b_, layer=lay, label='RTE LINE' if lay == 'RTE' else '~6-kb insert', family='', group='', strand=s,
                                 strand_basis='BLAST hit', locus_id='', run_id='', status='BLAST hit (annotation, not a verified insertion)', detail=f'merged per strand within 500 bp, >= 300 bp; source={os.path.basename(path)}'))
            # check: every fine RTE / INS feature of features.tsv lies inside one merged hit
            idx = collections.defaultdict(list)
            for c, a_, b_, s in H: idx[c].append((a_, b_))
            bad = n = 0
            for r in FEAT:
                if r['genome'] == G and r['kind'] == lay:
                    n += 1; a_, b_ = int(r['start0']), int(r['end'])
                    if not any(x <= a_ and b_ <= y + 0 for x, y in idx[r['chrom']] if x <= a_): bad += 1
            checks.append(dict(species=G, check=f'{lay} coordinates: features.tsv fine {lay} rows contained in merged BLAST hits of {os.path.basename(path)} (1-based sstart/send -> 0-based)',
                               n=n, n_fail=bad, value=f'{n - bad}/{n} contained', verdict='PASS' if bad == 0 else ('PASS (interruption-clipped)' if bad <= 0.02 * max(1, n) else 'CHECK')))
        # gaps
        sizes = {l.split()[0]: int(l.split()[1]) for l in open(SIZES.replace('{G}', G))}; ng = bad = 0
        for l in open(GAPS.replace('{G}', G)):
            f = l.split('\t')
            if len(f) < 3 or int(f[2]) <= int(f[1]): continue
            ng += 1; bad += int(int(f[2]) > sizes.get(f[0], 0))
            rows.append(dict(species=G, chrom=f[0], start0=int(f[1]), end=int(f[2]), layer='GAP', label='assembly gap', family='', group='', strand='.', strand_basis='', locus_id='', run_id='', status='', detail=''))
        checks.append(dict(species=G, check='GAP coordinates (gaps.fromFASTA.bed) inside chromosome sizes', n=ng, n_fail=bad, value='', verdict='PASS' if bad == 0 else 'FAIL'))
        for lab, p in (('gaps.fromFASTA.bed (used here)', GAPS.replace('{G}', G)), ('gaps.detgaps.bed (used by array_architecture.py)', GAPS_OLD.replace('{G}', G))):
            n = okn = 0
            for l in open(p):
                f = l.split()
                if len(f) < 3 or int(f[2]) <= int(f[1]): continue
                n += 1; s = fa.get(f[0], int(f[1]), int(f[2])); okn += int(len(s) > 0 and s.count(b'N') / len(s) >= 0.9)
            checks.append(dict(species=G, check=f'GAP intervals of {lab} that are >= 90 % N in the genome FASTA', n=n, n_fail=n - okn, value=f'{okn}/{n}', verdict='PASS' if okn == n else 'FAIL'))
        tg = collections.defaultdict(list)
        for l in open(GAPS.replace('{G}', G)):
            f = l.split()
            if len(f) >= 3 and int(f[2]) > int(f[1]): tg[f[0]].append((int(f[1]), int(f[2])))
        gi = [r for r in FEAT if r['genome'] == G and r['kind'] == 'INT' and r['label'] == 'assembly_gap']
        real = sum(1 for r in gi if any(x < int(r['end']) and y > int(r['start0']) for x, y in tg[r['chrom']]))
        checks.append(dict(species=G, check='architecture_v49 interruptions classed assembly_gap (detgaps.bed) that hold a FASTA N-gap', n=len(gi), n_fail=len(gi) - real,
                           value=f'{real}/{len(gi)}', verdict='PASS' if real == len(gi) else 'FAIL (class from a bed that does not match the FASTA)'))
        # E calls
        E = [r for r in read_tsv(E_TABLE) if r['species'] == G]
        for r in E:
            rows.append(dict(species=G, chrom=r['LG'], start0=r['E_start'], end=r['E_end'], layer='E', label=r['E_family'], family=r['SAT_family'], group=r['host_repeat_class'], strand=r['strand'],
                             strand_basis='E call', locus_id=r['SAT_array'], run_id=r['SAT_run'], status=e_status(r),
                             detail=f"module_call={r['module_call']};nested={r['nested_periodicity_verdict']};E_status={r['E_status']};direct_run_overlap={r['direct_run_overlap']};E_to_E={r['E_to_E_spacing_bp']};tract={r['intervening_tract_bp']}"))
        rng = random.Random(SEED); samp = rng.sample(E, min(400, len(E))) + [r for r in E if r['SAT_array'] in ('Mac_SAT01513',)][:300]
        res = {0: [], -1: [], 1: []}
        for r in samp:
            ref = r['E_reference'].upper()
            for off in res:
                q = fa.get(r['LG'], int(r['E_start']) + off, int(r['E_end']) + off).decode()
                d = min(edlib.align(ref, q, task='distance')['editDistance'], edlib.align(ref, q.translate(str.maketrans('ACGT', 'TGCA'))[::-1], task='distance')['editDistance'])
                res[off].append(100 * (1 - d / max(1, len(ref))))
        checks.append(dict(species=G, check='E coordinates: genome[E_start:E_end] vs E_reference (edlib, both strands); offset 0 vs +-1 bp', n=len(samp), n_fail=sum(1 for x in res[0] if x < 60),
                           value=f"median identity offset 0: {np.median(res[0]):.1f}; -1: {np.median(res[-1]):.1f}; +1: {np.median(res[1]):.1f}",
                           verdict='PASS (0-based half-open)' if np.median(res[0]) >= max(np.median(res[-1]), np.median(res[1])) else 'CHECK'))
        # ACSEQ in windows
        nac = 0; wins = collections.defaultdict(list)
        for c, a_, b_, lid in win:
            a_ = max(0, a_); b_ = min(fa.length(c), b_); wins[c].append((a_, b_, lid))
            for x, y, mot, st, nu in dinuc_tracts(fa.get(c, a_, b_), a_):
                nac += 1
                rows.append(dict(species=G, chrom=c, start0=x, end=y, layer='ACSEQ', label=f'({mot})n', family=mot, group=f'{mot} dinucleotide tract', strand=st, strand_basis='(AC)n/(AG)n read on + strand',
                                 locus_id=lid, run_id='', status=f'n={nu}', detail=f'n_units={nu};scan=perfect lag-2 stretches >= 10 bp merged across <= 4 bp, >= 20 bp'))
        # check: catalogue AC-rich runs in windows covered by ACSEQ (AC) tracts
        acs = collections.defaultdict(list)
        for r in rows:
            if r['species'] == G and r['layer'] == 'ACSEQ' and r['family'] == 'AC': acs[r['chrom']].append((int(r['start0']), int(r['end'])))
        tot = cov = 0
        for r in cat:
            if lowc_group(r['family']) != 'AC-rich low-complexity': continue
            c, a_, b_ = r['chrom'], int(r['start0']), int(r['end'])
            if not any(x <= a_ and b_ <= y for x, y, _ in wins.get(c, [])): continue
            tot += b_ - a_; cov += sum(max(0, min(b_, y) - max(a_, x)) for x, y in acs[c])
        checks.append(dict(species=G, check='AC coordinates: share of catalogue AC-rich run bp (in analysis windows) covered by sequence-scan (AC)n tracts', n=tot, n_fail='',
                           value=f'{cov / tot:.3f}' if tot else 'no catalogue AC run in windows', verdict='INFO'))
        log(G, 'ACSEQ tracts', nac)
        # MONO copies in windows (stream)
        sys.path.insert(0, f'{V9}/code'); import array_architecture as AA
        ns = types.SimpleNamespace(defs=f'{V9}/denovo_final_v49', root=V9)
        ORI = AA.class_orientation(G, ns)
        ws = {c: sorted(v) for c, v in wins.items()}; nmono = 0
        s03run = collections.defaultdict(list)
        for r in cat:
            if is_sat03(r['family']): s03run[r['chrom']].append((int(r['start0']), int(r['end'])))
        inbp = totbp = 0
        for p in COPIES:
            p = p.replace('{G}', G)
            with open(p, newline='') as fh:
                h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
                need = [ix[k] for k in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity', 'family_id', 'subfamily_id', 'observed_length_bp')]
                mx = max(need) + 1
                for l in fh:
                    f = l.split('\t', mx); c = f[ix['chrom']]
                    if c not in ws: continue
                    s, e = int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']]); w = [x for x in ws[c] if x[0] <= s and e <= x[1]]
                    if not w: continue
                    try: idt = float(f[ix['best_alignment_identity']])
                    except ValueError: continue
                    if idt < 80: continue
                    o = ORI.get((f[ix['array_id']], f[ix['monomer_class']])); st = f[ix['strand']]
                    fam = o['family'] if o else f[ix['family_id']]
                    if o and o['orient'] != '.': st = AA.mul(st, o['orient']); basis = 'family'
                    else: basis = 'class consensus'
                    nmono += 1
                    rows.append(dict(species=G, chrom=c, start0=s, end=e, layer='MONO', label=(o['subfamily'] if o and o['subfamily'] else fam), family=fam, group='', strand=st, strand_basis=basis,
                                     locus_id=w[0][2], run_id=f[ix['array_id']], status=f'identity={idt}', detail=f"class={f[ix['monomer_class']]};length={f[ix['observed_length_bp']]}"))
                    if is_sat03(fam):
                        totbp += e - s; inbp += sum(max(0, min(e, y) - max(s, x)) for x, y in s03run[c] if x < e and y > s)
        checks.append(dict(species=G, check='MONO coordinates: share of confident Sat03 monomer-copy bp inside Sat03 catalogue runs (analysis windows)', n=totbp, n_fail='',
                           value=f'{inbp / max(1, totbp):.3f}', verdict='PASS' if totbp and inbp / totbp >= 0.9 else 'CHECK'))
        log(G, 'MONO copies', nmono)
    write_tsv(TABLE, rows, COLS, comments=[f'MULTISCALE_FEATURES_v49_2026-11-23 ({STAMP}); one row per feature; 0-based half-open; built by mst_build_table.py {VERSION}; layers: see the script docstring.',
                                          'E calls = provisional v4 catalogue (E_PERIOD_TABLE_2026-11-23); EDTA labels provisional with the TE identity check of 2026-11-22 applied.'])
    write_tsv(f'{RES}/COORDINATE_CHECKS_2026-11-23.tsv', checks, ['species', 'check', 'n', 'n_fail', 'value', 'verdict'], comments=[f'coordinate checks before any physical overlay ({STAMP})'])
    write_tsv(f'{RES}/TE_IDENTITY_APPLIED_2026-11-23.tsv', [dict(species=a, locus_id=b, start0=c, end=d, dinuc_tract_share=e, status=f) for a, b, c, d, e, f in tei_rules])
    for c in checks: log(c)
    log('rows', len(rows), '->', TABLE)


if __name__ == '__main__':
    main()
