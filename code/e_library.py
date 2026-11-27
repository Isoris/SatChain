#!/usr/bin/env python3
"""e_library.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 5): THE E LIBRARY, the second library of the chain,
released next to the satDNA family library (stage G_library_igv / export_library_v1.py: one table, one FASTA, a manifest with checksums).

Entries (column entry_type; nothing here is a monomer, and a module period is never used as one):
  primitive_motif   one per genome and canonical motif of the seeds (fork/<G>/e_seeds.tsv): seeds, bp, whether the scan read it
                    (motifs not scanned are entries with scan_state = not_scanned and the reasons of <G>_seeds_not_scanned.tsv).
  E_element         one per element of the compound scan (<G>_elements.tsv): reference sequence, copies, status of the scan
                    (element / not above chance / two copies genome-wide) and status_calibrated = the best class of the calibrated
                    catalogue (catalogue/catalogue_all.tsv: CONFIRMED > CANDIDATE > UNRESOLVED) among the compound blocks that hold
                    >= 2 copies of it; 'not_calibrated' when the catalogue stage has not run (never a class by default).
  compound_module   one per genome, motif and E element that was tested in a block: (motif)n + E, start-to-start module period, test
                    result. The test is epm_modules.test_unit (imported, unedited) on the copy starts of ONE element in ONE block:
                    S against NEG-uniform and NEG-phase (1000 draws each), shift robustness (200 draws); BH q per genome over all
                    tested units; module support = q <= 0.05 and >= 95 % shift-robust (the calibrated rule of the v4.9 module lane).
                    A block x element with fewer than 3 copies is 'untestable' with that reason, never 'no module'.
                    The FASTA record of a module = one genomic instance (E start to the next E start) closest to the median period.
Stable ids: an element id of the scan (Mac_AC_E12) is an ordinal of one run. library_id = <G>_E_<motif>_<first 8 hex of sha1 of the
reference>; the scan name is kept in the column scan_name.

Reads  <compounds>/<G>_{elements,element_copies,compounds,regions,seeds_not_scanned}.tsv, <compounds>/catalogue/catalogue_all.tsv
       (optional), <run>/fork/<G>/e_seeds.tsv, the genome FASTA through its .fai.
Writes <out>/E_library.tsv, E_library.fa, E_modules_tested.tsv (every block x element with its test: the occurrences the rejoin reads),
       E_library_sources.tsv (state of every source), MANIFEST.tsv (file, rows, md5, source stage, library, version).
usage: e_library.py [--genomes G ...] [--compounds <dir>] [--fork-root <dir>] [--out <dir>] [--version X]
       (defaults: genomes of the call; <run>/epath/compounds; <run>/fork; <run>/epath/library; settings library_version)"""
import argparse, collections, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule
import layers_common as LC
import checkpoint as CK          # v5.0 checkpoint (2026-11-27): unit = genome x motif of the module tests; --fresh = start again
RANK = {'CONFIRMED': 3, 'CANDIDATE': 2, 'UNRESOLVED': 1}
SEED = 20261126


def eid(G, motif, ref): return f'{G}_E_{motif}_{hashlib.sha1(ref.encode()).hexdigest()[:8]}'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--compounds', default=''); ap.add_argument('--fork-root', default=''); ap.add_argument('--out', default='')
    ap.add_argument('--version', default=''); CK.add_args(ap)
    a = ap.parse_args(); R = sc5.run_root(); C = a.compounds or f'{R}/epath/compounds'; FR = a.fork_root or f'{R}/fork'; OUT = a.out or f'{R}/epath/library'
    GEN = a.genomes or sc5.genomes(); ver = a.version or str(sc5.switch('library_version', '') or 'unversioned'); os.makedirs(OUT, exist_ok=True)
    os.environ.setdefault('SATCHAIN_GENOMES', ','.join(GEN))
    import numpy as np
    import module_test as EM                                   # the module test (test_unit, bh, ROB_MIN): the side-effect-free copy that fork_evidence.py uses too (one test in the chain)
    SRC = LC.Sources(R); LIB, MOD, FA = [], [], []
    catp = os.path.join(C, 'catalogue', 'catalogue_all.tsv'); cat = LC.rd(catp); have_cat = os.path.exists(catp)
    SRC.add('all', 'calibrated compound catalogue', catp, rows_in_file=len(cat), note='' if have_cat else 'stage e_catalogue not run: status_calibrated = not_calibrated for every element and module')
    ccls = {(r['genome'], r['motif'], r['block']): r['class'] for r in cat}
    _h = os.path.dirname(os.path.abspath(__file__))
    CPL = CK.Checkpoint(OUT, 'e_library_modules', dict(step='e_library module tests', seed=SEED, genomes=GEN, all_genomes=sc5.all_genomes(), catalogue=CK.md5_of(catp) if have_cat else 'absent',
                                                       inputs={f'{G}_{n}': (CK.md5_of(os.path.join(C, f'{G}_{n}.tsv')) if os.path.exists(os.path.join(C, f'{G}_{n}.tsv')) else 'absent') for G in GEN for n in ('elements', 'element_copies', 'compounds')},
                                                       code={f: CK.md5_of(os.path.join(_h, f)) for f in ('e_library.py', 'module_test.py', 'layers_common.py', 'checkpoint.py')}), fresh=True if a.fresh else None)
    for G in GEN:
        P = lambda n: os.path.join(C, f'{G}_{n}.tsv')
        if not os.path.exists(P('compounds')):
            SRC.add(G, 'compound scan', P('compounds'), note='stage e_scan not run for this genome: no E entries, no module entries'); continue
        els = LC.rd(P('elements')); cop = LC.rd(P('element_copies')); cmp_ = LC.rd(P('compounds')); regs = LC.rd(P('regions')); nsc = LC.rd(P('seeds_not_scanned'))
        for n, t in (('elements', els), ('element_copies', cop), ('compounds', cmp_), ('regions', regs), ('seeds_not_scanned', nsc)): SRC.add(G, f'compound scan: {n}', P(n), rows_in_file=len(t))
        sp = os.path.join(FR, G, 'e_seeds.tsv'); seeds = LC.rd(sp); SRC.add(G, 'e_seeds', sp, rows_in_file=len(seeds), note='' if os.path.exists(sp) else 'primitive-motif entries come from the scan regions only')
        fa = LC.Fai(sc5.fasta(G)); blk = {(r['motif'], r['block']): r for r in cmp_}
        # ---- primitive motifs
        pm = collections.defaultdict(lambda: dict(seeds=0, bp=0, src=collections.Counter()))
        for r in seeds:
            d = pm[r['motif']]; d['seeds'] += 1; d['bp'] += int(r['end']) - int(r['start0'])
            for s in r['seed_source'].split(';'): d['src'][s] += 1
        # bp of motif = the EXACT tracts of the direct scan (e_tracts.tsv); a seed is a region to read and gives no bp of motif (review finding 2)
        pt = os.path.join(FR, G, 'e_tracts.tsv'); ntr = collections.Counter(); tbp = collections.Counter(); have_tr = os.path.exists(pt)
        if have_tr:
            with open(pt, encoding='utf-8') as fh:
                hd = None
                for l in fh:
                    if l.startswith('#'): continue
                    f = l.rstrip('\n').split('\t')
                    if hd is None: hd = {k: i for i, k in enumerate(f)}; continue
                    ntr[f[hd['motif']]] += 1; tbp[f[hd['motif']]] += int(f[hd['bp']])
        SRC.add(G, 'e_tracts', pt, rows_in_file=sum(ntr.values()), note='' if have_tr else 'stage e_seeds not run: copies and tract_bp of the primitive motifs are BLANK')
        scanned = collections.Counter(r['motif'] for r in regs); why = collections.defaultdict(collections.Counter); nns = collections.Counter()
        for r in nsc: why[r['motif']][r['reason'].split(' (')[0]] += 1; nns[r['motif']] += 1
        nb = collections.Counter(r['motif'] for r in cmp_); nbc = collections.Counter(r['motif'] for r in cmp_ if r['class'] == 'compound'); bbp = collections.Counter()
        for r in cmp_: bbp[r['motif']] += int(r['length_bp'])
        for m in sorted(set(pm) | set(scanned) | set(ntr), key=lambda m: (len(m), m)):
            if not m or set(m) - set('ACGT'): continue
            d = pm.get(m, dict(seeds='', bp='', src={})); st = 'scanned' if scanned[m] and not nns[m] else 'partly_scanned' if scanned[m] else 'not_scanned'
            l, dg = LC.size_bins(len(m))
            LIB.append(dict(library_id=f'{G}_M_{m}', entry_type='primitive_motif', genome=G, motif=m, period_bp=len(m), sequence=m, length_bp=len(m), size_bin_legacy_v49=l, size_bin_design=dg,
                            scan_state=st, n_tracts=ntr[m] if have_tr else '', tract_bp=tbp[m] if have_tr else '', n_seeds=d['seeds'], seed_span_bp=d['bp'], seed_sources=';'.join(f'{k}:{v}' for k, v in sorted(d['src'].items())), n_seeds_not_scanned=nns[m] if os.path.exists(P('seeds_not_scanned')) else '',
                            not_scanned_reasons=';'.join(f'{k}:{v}' for k, v in why[m].most_common()), scan_regions=scanned[m], blocks=nb[m], block_bp=bbp[m], compound_blocks=nbc[m],
                            source_table=f'fork/{G}/e_seeds.tsv + {G}_regions.tsv'))
            FA.append((f'{G}_M_{m}', f'primitive_motif period={len(m)} scan_state={st}', m))
        # ---- E elements
        bycopy = collections.defaultdict(list)
        for r in cop: bycopy[r['element']].append(r)
        ids = {}; refseq = {r['element']: r['reference_sequence'] for r in els}
        for r in els:
            e = r['element']; ref = r['reference_sequence']; lid = eid(G, r['motif'], ref)
            if lid in ids.values(): lid += '_' + e.split('_')[-1]      # two elements of one motif with the same reference: keep both, said in the id
            ids[e] = lid; cc = bycopy.get(e, []); perb = collections.Counter(c['block'] for c in cc)
            cb = [b for b, n in perb.items() if n >= 2 and blk.get((r['motif'], b), {}).get('class') == 'compound']
            if not have_cat: sc_ = 'not_calibrated'
            elif not cb: sc_ = 'no_compound_block_with_2_copies'
            else:
                k = [ccls.get((G, r['motif'], b)) for b in cb]; k = [x for x in k if x]
                sc_ = max(k, key=lambda x: RANK.get(x, 0)) if k else 'compound_block_not_in_catalogue'
            LIB.append(dict(library_id=lid, entry_type='E_element', genome=G, motif=r['motif'], period_bp=len(r['motif']), sequence=ref, length_bp=len(ref), scan_name=e, copies=r['copies'],
                            blocks=len(perb), blocks_with_2plus_copies=r['blocks_with_2plus_copies'], chromosomes=r['chromosomes'], status_scan=r['status'], status_calibrated=sc_,
                            calibrated_blocks=';'.join(f'{k}:{v}' for k, v in sorted(collections.Counter(ccls.get((G, r['motif'], b), 'not in catalogue') for b in cb).items())) if have_cat else '',
                            median_divergence_pct=r['median_divergence_pct_element_columns'], share_identical=r['share_identical'], chance_rule=r['chance_threshold_copies'],
                            source_table=f'{G}_elements.tsv'))
            FA.append((lid, f'E_element motif={r["motif"]} scan_name={e} copies={r["copies"]} status_scan={r["status"].replace(" ", "_")} status_calibrated={sc_}', ref))
        # ---- compound modules: every block x element, tested when >= 3 copies
        rng = np.random.default_rng(SEED + sc5.all_genomes().index(G) if G in sc5.all_genomes() else SEED); units = collections.defaultdict(list)
        for r in cop: units[(r['motif'], r['block'], r['element'])].append(r)
        rowsG = []
        # v5.0 checkpoint (2026-11-27): UNIT = genome x motif of the module tests (about 7,800 tests genome-wide, minutes). The rows of a motif and
        # the generator state after it are saved (<out>/_checkpoint/e_library_modules.jsonl); a restart takes them back and puts the state back,
        # so the draws of the following motifs are the same as in an uninterrupted run (DRAWS IDENTICAL to the code before: one generator per
        # genome, units in sorted order). One process; units strictly in order.
        _todo = sorted(units.items(), key=lambda kv: (kv[0][0], int(kv[0][1]), kv[0][2])); _mot = None; _n0 = 0
        def _save_mot():
            CPL.save(f'{G}|{_mot}', dict(rows=[dict(r, _x=r['_x'].tolist()) if '_x' in r else r for r in rowsG[_n0:]], rng=rng.bit_generator.state))
        for (motif, b, e), v in _todo:
            if motif != _mot:
                if _mot is not None and not CPL.done(f'{G}|{_mot}'): _save_mot()
                _mot = motif; _n0 = len(rowsG)
                if CPL.done(f'{G}|{motif}'):
                    sv = CPL.get(f'{G}|{motif}'); rng.bit_generator.state = sv['rng']
                    for r in sv['rows']:
                        if '_x' in r: r['_x'] = np.array(r['_x'])
                        rowsG.append(r)
            if CPL.done(f'{G}|{motif}'): continue
            if e not in ids: continue
            v.sort(key=lambda r: int(r['start0'])); x = np.array([int(r['start0']) for r in v]); bk = blk.get((motif, b), {}); ch = v[0]['chrom']
            row = dict(genome=G, set='', array_id='', monomer_class='', chrom=ch, start0=int(x[0]), end=max(int(r['end']) for r in v), module_id=f'{ids[e]}|b{b}', motif=motif, period_bp=len(motif),
                       block=b, block_start0=bk.get('start0', ''), block_end=bk.get('end', ''), block_class=bk.get('class', ''), E_library_id=ids[e], E_scan_name=e, E_reference_bp=len(refseq[e]),
                       copies=len(v), status_calibrated_block=ccls.get((G, motif, b), 'not_in_catalogue') if have_cat else 'not_calibrated')
            if len(v) < EM.MIN_OCCURRENCES: row.update(test_result='untestable', reason=f'{len(v)} cop{"y" if len(v) == 1 else "ies"} of the element in the block (the test needs >= {EM.MIN_OCCURRENCES})')
            else:
                dd = np.diff(x); M0 = float(np.median(dd)); lo = int(x[0] - max(M0, 1)); hi = int(x[-1] + max(M0, 1)) + 1
                if bk: lo = max(lo, int(bk['start0'])); hi = min(hi, int(bk['end']))
                t = EM.test_unit(x, lo, hi, len(motif), rng)
                row.update(module_period_bp=round(t['M'], 1), tract_bp_median=round(float(np.median([int(y['start0']) - int(z['end']) for z, y in zip(v, v[1:])])), 1),
                           spacing_cv=round(float(np.std(dd) / np.mean(dd)), 3) if np.mean(dd) > 0 else '', S_obs=round(t['S'], 3), S_NEG_uniform_mean=round(t['S_NEG_uniform_mean'], 3),
                           S_NEG_phase_mean=round(t['S_NEG_phase_mean'], 3), P_NEG_uniform=round(t['P_uniform'], 4), P_NEG_phase=round(t['P_phase'], 4), P_module=round(t['P_module'], 4),
                           shift_robust_share=round(t['robust_share'], 3), _P=t['P_module'], _x=x, _rob=t['robust_share'])
            rowsG.append(row)
        if _mot is not None and not CPL.done(f'{G}|{_mot}'): _save_mot()
        tested = [r for r in rowsG if '_P' in r]
        if tested:
            for r, q in zip(tested, EM.bh([r['_P'] for r in tested])):
                r['q_BH_genome'] = round(float(q), 4); st = r['_rob'] >= EM.ROB_MIN      # the unrounded share against the cut (0.9496 must not pass as 0.95)
                r['test_result'] = 'module_support' if q <= 0.05 and st else 'module_call_not_shift_stable' if q <= 0.05 else 'no_module_support'; r['reason'] = ''
        MOD += rowsG
        bye = collections.defaultdict(list)
        for r in rowsG: bye[(r['motif'], r['E_library_id'], r['E_scan_name'])].append(r)
        for (motif, lid, e), v in sorted(bye.items()):
            T = [r for r in v if '_P' in r]; S = [r for r in T if r['test_result'] == 'module_support']; use = S or T
            per = sorted(r['module_period_bp'] for r in use); med = per[len(per) // 2] if per else ''
            res = (f'module_support in {len(S)} of {len(T)} tested blocks' if S else f'no_module_support ({len(T)} tested blocks)' if T else 'untestable (no block with 3 copies)')
            seq = ''; where = ''
            if use:
                best = min(use, key=lambda r: (r['_P'], -r['copies'], r['start0'])); x = best['_x']; d = np.diff(x); i = int(np.argmin(np.abs(d - best['module_period_bp'])))
                seq = fa.get(best['chrom'], int(x[i]), int(x[i + 1])); where = f"{best['chrom']}:{int(x[i])}-{int(x[i + 1])}"
            ref = next(r['reference_sequence'] for r in els if r['element'] == e)
            LIB.append(dict(library_id=lid.replace('_E_', '_CM_', 1), entry_type='compound_module', genome=G, motif=motif, period_bp=len(motif), sequence=seq, length_bp=len(seq) if seq else '', scan_name=e,
                            E_library_id=lid, E_reference=ref, module_period_bp=med, module_period_basis='blocks with module support' if S else 'tested blocks, none supported' if T else '',
                            module_period_min_max=f'{per[0]}-{per[-1]}' if per else '', tract_units_median=round((med - len(ref)) / len(motif), 1) if med != '' else '', blocks=len(v), blocks_tested=len(T),
                            blocks_module_support=len(S), q_BH_best=min((r['q_BH_genome'] for r in T), default=''), test_result=res, instance=where,
                            status_calibrated=('not_calibrated' if not have_cat else max((r['status_calibrated_block'] for r in v), key=lambda k: RANK.get(k, 0))), source_table='E_modules_tested.tsv'))
            if seq: FA.append((lid.replace('_E_', '_CM_', 1), f'compound_module motif={motif} E={lid} module_period_bp={med} instance={where} test={res.replace(" ", "_")}', seq))
    # the two libraries are parallel in form: the first columns (layers_common.LIB_KEY) are the same in satDNA_library.tsv (satlib_labels.py)
    for r in LIB:
        t = r['entry_type']
        if t == 'primitive_motif': r.update(evidence_label='motif_tract', status=r['scan_state'], copies=r['n_tracts'])
        elif t == 'E_element': r.update(evidence_label='not_applicable', status=r['status_calibrated'])       # an interruption element is not a class; it has no evidence label of its own
        else:
            r.update(evidence_label='compound_module' if r['blocks_module_support'] else 'unresolved', status=r['test_result'], copies=r['blocks'])
            r['size_bin_legacy_v49'], r['size_bin_design'] = LC.size_bins(r['module_period_bp'])
    LIBC = LC.LIB_KEY + ['motif', 'period_bp', 'scan_name', 'blocks', 'blocks_with_2plus_copies', 'chromosomes', 'status_scan', 'status_calibrated',
            'calibrated_blocks', 'median_divergence_pct', 'share_identical', 'chance_rule', 'E_library_id', 'E_reference', 'module_period_bp', 'module_period_basis', 'module_period_min_max', 'tract_units_median',
            'blocks_tested', 'blocks_module_support', 'q_BH_best', 'test_result', 'instance', 'scan_state', 'n_tracts', 'tract_bp', 'n_seeds', 'seed_span_bp', 'seed_sources', 'n_seeds_not_scanned',
            'not_scanned_reasons', 'scan_regions', 'block_bp', 'compound_blocks']
    order = {'primitive_motif': 0, 'E_element': 1, 'compound_module': 2}
    # a call for some genomes keeps the entries of the other genomes already in the joint tables (review finding 20)
    oldL = LC.other_genome_rows(os.path.join(OUT, 'E_library.tsv'), GEN); oldM = LC.other_genome_rows(os.path.join(OUT, 'E_modules_tested.tsv'), GEN); keepid = {r['library_id'] for r in oldL}; oldF = []
    if keepid and os.path.exists(os.path.join(OUT, 'E_library.fa')):
        for l in open(os.path.join(OUT, 'E_library.fa'), encoding='utf-8'):
            if l.startswith('>'): oldF.append([l[1:].split()[0], l[1:].strip().split(' ', 1)[-1], ''])
            elif oldF: oldF[-1][2] += l.strip()
        oldF = [tuple(x) for x in oldF if x[0] in keepid]
    if oldL: print(f'joint tables: entries of {sorted({r["genome"] for r in oldL})} kept from the existing library (not in this call)', flush=True)
    for r in oldM: r['start0'] = int(r['start0']); r['end'] = int(r['end'])
    LIB += oldL; MOD += oldM; FA = oldF + FA; ALLG = sorted({r['genome'] for r in LIB} | set(GEN))
    LIB.sort(key=lambda r: (ALLG.index(r['genome']), order[r['entry_type']], len(r['motif']), r['motif'], r['library_id']))
    head = [f'SatChain E library v{ver} (e_library.py): primitive motifs, E elements, compound modules. Descriptive entries: no mechanism, no HOR, a module period is not a monomer.',
            'status_calibrated: CONFIRMED / CANDIDATE / UNRESOLVED of the calibrated compound catalogue (raw P cuts, not adjusted q); not_calibrated = that stage has not run.',
            'compound_module test: epm_modules.test_unit per block x element (>= 3 copies), BH q per genome, module_support = q <= 0.05 and >= 95 % shift-robust.',
            'copies = seeds (primitive_motif), copies (E_element), blocks holding the element (compound_module). evidence_label: motif_tract by definition for a primitive motif; compound_module only with module',
            'support in >= 1 block, else unresolved (the test result is in status); not_applicable for an E element. No entry is selected or dropped by unit length: size bins are columns.']
    LC.wr(os.path.join(OUT, 'E_library.tsv'), LIBC, LIB, head)
    MC = LC.KEY + ['module_id', 'motif', 'period_bp', 'block', 'block_start0', 'block_end', 'block_class', 'E_library_id', 'E_scan_name', 'E_reference_bp', 'copies', 'module_period_bp', 'tract_bp_median', 'spacing_cv',
                   'S_obs', 'S_NEG_uniform_mean', 'S_NEG_phase_mean', 'P_NEG_uniform', 'P_NEG_phase', 'P_module', 'q_BH_genome', 'shift_robust_share', 'test_result', 'reason', 'status_calibrated_block']
    MOD.sort(key=lambda r: (ALLG.index(r['genome']) if r['genome'] in ALLG else 99, r['chrom'], r['start0'], r['end'], r['module_id']))
    LC.wr(os.path.join(OUT, 'E_modules_tested.tsv'), MC, MOD, [f'E_modules_tested.tsv (e_library.py, library v{ver}): one row per block x E element with >= 2 copies; start0 / end = first copy start to last copy end; fixed seed {SEED}'])
    with open(os.path.join(OUT, 'E_library.fa'), 'w', encoding='utf-8', newline='\n') as fh:
        for n, d, s in FA: fh.write(f'>{n} {d}\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n')
    SRC.write(os.path.join(OUT, 'E_library_sources.tsv'))
    man = [dict(file='E_library.tsv', rows=len(LIB), source_stage='e_library'), dict(file='E_library.fa', rows=len(FA), source_stage='e_library'),
           dict(file='E_modules_tested.tsv', rows=len(MOD), source_stage='e_library'), dict(file='E_library_sources.tsv', rows=len(SRC.rows), source_stage='e_library')]
    for m in man: m.update(md5=LC.md5(os.path.join(OUT, m['file'])), library='E', version=ver)
    LC.wr(os.path.join(OUT, 'MANIFEST.tsv'), LC.MANIFEST_COLS, man); CPL.finish()
    c = collections.Counter((r['genome'], r['entry_type']) for r in LIB)
    for G in GEN: print(f'{G}: E library v{ver}: ' + ', '.join(f'{k} {c[(G, k)]}' for k in order) + f'; module tests: ' + ', '.join(f'{k} {v}' for k, v in sorted(collections.Counter(r['test_result'] for r in MOD if r['genome'] == G).items())), flush=True)
    print(f'-> {OUT}/E_library.tsv, E_library.fa, E_modules_tested.tsv, MANIFEST.tsv', flush=True)


if __name__ == '__main__':
    main()
