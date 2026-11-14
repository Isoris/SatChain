"""Synthetic tests for the review R5 fixes and the author's classification choices A-E (2026-11-10): classify_rules.py, 59b, 59 (two
passes), 59h. Runs both ways:  python -E -P tests/test_r5_classification.py   and   python -P -m pytest tests/test_r5_classification.py -q.
All data are synthetic, written to a temp dir; nothing real is read. Known truths:
  rules  intact gene + 59b gene array at ratio 0.753 (MacSat6328-like) is a gene array (cause B fixed; the 2026-11-07 rule said
         unresolved); annotation gene array + degraded unit gene = unresolved cause A; intact gene without annotation call = cause C;
         gene-derived unit without annotation call = satellite with sequence_origin 5S-derived.
  59b    ov() sees a merged feature that starts 300 kb before the run (the old 100-kb look-back missed it); rdna45s() groups barrnap
         18S / 5.8S / 28S into loci and counts max(18S, 28S) per locus.
  59     pass 1 = the 59b label (element_class == element_class_59b); pass 2 with 59g + hand decisions: unresolved family -> element_class
         'unresolved', tier 'unresolved', both centromere columns 'na', not in the satellite tiers; gene-derived satellite -> satellite
         with sequence_origin; hand decision overrides 59g; a pass-2 run missing from the pass-1 catalogue is refused.
  59h    a family id with runs in both catalogues is 'shared' (same_family_id); satellite_bp_share_shared counts satellite bp only."""
import os, sys, csv, gzip, tempfile, subprocess, importlib.util, random
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.join(HERE, '..', 'satchain'); NL = chr(10)
sys.path.insert(0, SC)
import classify_rules as CR


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('.', '_'), os.path.join(SC, name + '.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def run(script, args, ok=True):
    r = subprocess.run([sys.executable, '-E', '-P', os.path.join(SC, script)] + [str(x) for x in args], capture_output=True, text=True)
    if ok: assert r.returncode == 0, f'{script} failed:\n{r.stdout[-2000:]}\n{r.stderr[-3000:]}'
    return r


def tsv(p): return list(csv.DictReader(open(p), delimiter='\t'))


def wtsv(p, rows, cols=None):
    os.makedirs(os.path.dirname(p), exist_ok=True); cols = cols or list(rows[0])
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n', extrasaction='ignore'); w.writeheader(); w.writerows(rows)


def wgz(p, lines):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with gzip.open(p, 'wt') as fh: fh.write(''.join(l + '\n' for l in lines))


# ------------------------------------------------------------------ rules
def test_rules_cause_b_fixed():
    s = CR.seq_axis(1.0, 1.0); assert s == 'intact_gene'
    assert CR.rule(s, 'gene_array:snRNA_U4') == 'gene_array'
    assert CR.rule_old(s, 'gene_array:snRNA_U4', '0.753') == 'unresolved'          # the 2026-11-07 rule
    assert CR.threshold_sensitive('0.753') and not CR.threshold_sensitive('0.95') and not CR.threshold_sensitive('')


def test_rules_causes_a_c_and_origin():
    der = CR.seq_axis(0.77, 0.90); assert der == 'gene_derived'
    assert CR.rule(der, 'gene_array:tRNA') == 'unresolved' and CR.unresolved_cause(der, 'gene_array:tRNA') == 'A'
    assert CR.unresolved_cause('none', 'gene_array:tRNA') == 'A'
    assert CR.rule('intact_gene', 'satellite') == 'unresolved' and CR.unresolved_cause('intact_gene', 'satellite') == 'C'
    gd = CR.seq_axis(0.78, 0.81); assert CR.rule(gd, 'satellite') == 'gene_derived_satellite'     # GarSat04-like
    assert CR.label_of_record('gene_derived_satellite', 'satellite', '5S') == 'satellite'
    assert CR.sequence_origin(gd, '5S') == '5S-derived' and CR.sequence_origin(gd, 'tRNA') == 'tRNA-derived'
    assert CR.sequence_origin('intact_gene', '5S') == 'none' and CR.sequence_origin('none', '') == 'none'
    assert CR.label_of_record('unresolved', 'gene_array:tRNA', 'tRNA') == 'unresolved'
    assert CR.label_of_record('gene_array', 'gene_array:5S_rRNA', '5S') == 'gene_array:5S_rRNA'
    assert CR.label_of_record('gene_array', 'satellite', '5S') == 'gene_array:5S_rRNA'           # class from 59g when 59b has none
    assert CR.unit_subtype('gene_array:tRNA', 'gene_in_long_unit') == 'long_unit_carrying_gene'
    assert CR.unit_subtype('gene_array:5S_rRNA', 'gene_plus_spacer') == 'gene_plus_spacer' and CR.unit_subtype('satellite', 'gene_plus_spacer') == 'na'
    try: CR.label_of_record('gene_derived', 'satellite', ''); raise AssertionError('unknown label accepted')
    except ValueError: pass


# ------------------------------------------------------------------ 59b
def test_59b_ov_long_feature_and_45s():
    ga = load('59b_gene_arrays')
    d = {'chr1': [(0, 400_000)]}                       # a merged feature starting 300 kb before the run
    assert ga.ov(d, 'chr1', 300_000, 301_000) == (1000, 1)
    with tempfile.TemporaryDirectory() as t:
        o = os.path.join(t, 'ovl'); G = 'Gar'
        wgz(os.path.join(o, f'fClaHyb_{G}.rRNA.sorted.gff3.gz'), [
            'chr1\tbarrnap\trRNA\t1001\t1120\t.\t+\t.\tName=5S_rRNA;product=5S ribosomal RNA',
            'chr2\tbarrnap\trRNA\t1001\t2800\t.\t+\t.\tName=18S_rRNA;product=18S ribosomal RNA',
            'chr2\tbarrnap\trRNA\t3001\t3155\t.\t+\t.\tName=5_8S_rRNA;product=5.8S ribosomal RNA',
            'chr2\tbarrnap\trRNA\t3301\t8000\t.\t+\t.\tName=28S_rRNA;product=28S ribosomal RNA',
            'chr2\tbarrnap\trRNA\t20001\t21800\t.\t+\t.\tName=18S_rRNA;product=18S ribosomal RNA',
            'chr2\tbarrnap\trRNA\t22301\t24000\t.\t+\t.\tName=28S_rRNA;product=28S ribosomal RNA (partial);note=aligned only 40 percent',
            'chr3\tbarrnap\trRNA\t5000001\t5001500\t.\t-\t.\tName=28S_rRNA;product=28S ribosomal RNA (partial);note=aligned only 30 percent'])
        feats, rec = ga.rdna45s(G, o)
        assert len(feats) == 6 and rec['n_loci'] == 2 and rec['copies_in_assembly'] == 3 and rec['n_full_length'] == 4, rec
        assert 'not estimable' in rec['record_text'] and feats[0]['start0'] == 1000


# ------------------------------------------------------------------ 59 two passes
U = 100
def world(t, G='Gar'):
    """chr1: 3 arrays of 100-bp units (FamA 10-30 kb, FamB 40-45 kb, FamC 60-62 kb); FamB is covered by tRNA genes (59b gene array);
    centromere interval 0-50 kb; EDTA empty. Returns the positional arguments of 59 and the paths."""
    rnd = random.Random(5); seq = ''.join(rnd.choice('ACGT') for _ in range(80_000))
    fa = os.path.join(t, 'g.fa')
    with open(fa, 'w', newline=NL) as fh: fh.write('>chr1\n' + '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60)) + '\n')
    open(fa + '.fai', 'w', newline=NL).write(f'chr1\t{len(seq)}\t6\t60\t61\n')
    OUT = os.path.join(t, 'out'); P = os.path.join(OUT, f'fClaHyb_{G}_satellites')
    arrays = [('A1', 10_000, 30_000, 'FamA'), ('B1', 40_000, 45_000, 'FamB'), ('C1', 60_000, 62_000, 'FamC')]
    wtsv(os.path.join(P, '02_satellite_arrays.tsv'), [dict(array_id=a, chrom='chr1', start_0based=s, end=e, period_mode_bp=U) for a, s, e, f in arrays])
    cop = []
    for a, s, e, f in arrays:
        for x in range(s, e, U):
            cop.append(dict(array_id=a, chrom='chr1', genomic_start_0based=x, genomic_end=x + U, monomer_class='C01', strand='+', best_alignment_identity=95.0,
                            complete_or_truncated='complete', family_id=f, sequence='A' * U))
    wtsv(os.path.join(P, '03_monomer_copies.tsv'), cop)
    wtsv(os.path.join(P, '03_array_consensus.tsv'), [dict(array_id=a, monomer_class='C01', consensus_GC_percent=50.0) for a, s, e, f in arrays])
    wtsv(os.path.join(P, '31_centromere_summary.tsv'), [dict(chrom='chr1', cen_start_0based=0, cen_end=50_000)])
    H = os.path.join(t, 'hmm'); os.makedirs(H)
    open(os.path.join(H, '56_runs_validated_q0.9.bed'), 'w', newline=NL).write(''.join(f'chr1\t{s}\t{e}\t{a}|hmm1|x\n' for a, s, e, f in arrays))
    F = os.path.join(t, 'func'); wgz(os.path.join(F, f'fClaHyb_{G}_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'), ['##gff-version 3'])
    O = os.path.join(t, 'ovl')
    wgz(os.path.join(O, f'fClaHyb_{G}.rRNA.sorted.gff3.gz'), ['chr1\tbarrnap\trRNA\t70001\t71800\t.\t+\t.\tName=18S_rRNA;product=18S ribosomal RNA'])
    wgz(os.path.join(O, f'fClaHyb_{G}.tRNA.sorted.gff3.gz'), [f'chr1\ttRNAscan\ttRNA\t{x + 1}\t{x + 72}\t.\t+\t.\tID=t{x}' for x in range(40_000, 45_000, U)])
    wgz(os.path.join(O, f'fClaHyb_{G}.miRNA.curated.sorted.gff3.gz'), ['##gff-version 3'])
    wgz(os.path.join(O, f'fClaHyb_{G}.rfam.all_classes.sorted.gff3.gz'), ['##gff-version 3'])
    return [G, OUT, H, '-', '-', '-', '-', F, fa], O


UC_COLS = ['family', 'unit_content_rule', 'unresolved_cause', 'gene_best_class', 'sequence_axis', 'unit_organization', 'te_frac', 'top_class_59b']


def test_59_two_passes():
    with tempfile.TemporaryDirectory() as t:
        pos, O = world(t)
        d1 = os.path.join(t, 'pass1'); run('59_final_catalogue.py', pos + [d1, '--overlays', O])
        c1 = tsv(os.path.join(d1, '59_catalogue_Gar.tsv')); fam = {r['family']: r for r in c1}
        assert all(r['element_class'] == r['element_class_59b'] and r['label_source'] == '59b' for r in c1)
        assert fam['FamB']['element_class'] == 'gene_array:tRNA' and fam['FamA']['element_class'] == 'satellite'
        assert os.path.exists(os.path.join(d1, '59_rDNA45S_record_Gar.tsv'))
        for r in c1: r['family_v46'] = r['family']                                 # what 59d does for existing-source runs
        p1 = os.path.join(t, 'pass1_59d.tsv'); wtsv(p1, c1)
        ucd = os.path.join(t, 'u59g')
        wtsv(os.path.join(ucd, '59g_unit_content_Gar.tsv'), [
            dict(family='FamA', unit_content_rule='gene_derived_satellite', unresolved_cause='', gene_best_class='5S', sequence_axis='gene_derived', unit_organization='gene_plus_spacer', te_frac=0.0, top_class_59b=''),
            dict(family='FamB', unit_content_rule='unresolved', unresolved_cause='A', gene_best_class='tRNA', sequence_axis='gene_derived', unit_organization='gene_in_long_unit', te_frac=0.4, top_class_59b='tRNA'),
            dict(family='FamC', unit_content_rule='unresolved', unresolved_cause='C', gene_best_class='tRNA', sequence_axis='intact_gene', unit_organization='gene_in_long_unit', te_frac=0.1, top_class_59b='')], UC_COLS)
        hand = os.path.join(t, 'hand.tsv')
        wtsv(hand, [dict(family='FamC', haplotype='Gar', rule_label_59g='unresolved', hand_decision='gene_array', decided_on='2026-11-10', decided_by='test', evidence='x', locus_note='y'),
                    dict(family='FamC', haplotype='Mac', rule_label_59g='unresolved', hand_decision='satellite', decided_on='2026-11-10', decided_by='test', evidence='x', locus_note='y')])
        d2 = os.path.join(t, 'pass2')
        run('59_final_catalogue.py', pos + [d2, '--overlays', O, '--unit-content', ucd, '--hand-decisions', hand, '--family-v46-from', p1])
        c2 = {r['family']: r for r in tsv(os.path.join(d2, '59_catalogue_Gar.tsv'))}
        a_, b_, c_ = c2['FamA'], c2['FamB'], c2['FamC']
        assert a_['element_class'] == 'satellite' and a_['sequence_origin'] == '5S-derived' and a_['putative_centromeric_array_L1'] == 'yes' and a_['label_source'] == '59g'
        assert b_['element_class'] == 'unresolved' and b_['element_class_59b'] == 'gene_array:tRNA' and b_['unresolved_cause'] == 'A'
        assert b_['tier'] == 'unresolved' and b_['putative_centromeric_array_L1'] == 'na' and b_['cen_candidate_ror'] == 'na' and b_['seq_cluster'] == 'na'
        assert c_['element_class'] == 'gene_array:tRNA' and c_['label_source'] == 'hand_decision' and c_['unit_subtype'] == 'long_unit_carrying_gene'   # Gar row only
        tiers = tsv(os.path.join(d2, '59_family_tiers_Gar.tsv')); sat = {r['family'] for r in tiers if r['element_class'] == 'satellite'}
        assert sat == {'FamA'}, sat
        summ = {(r['kind'], r['value']): r for r in tsv(os.path.join(d2, '59_summary_Gar.tsv'))}
        assert summ[('element_class', 'unresolved')]['n_runs'] == '1' and summ[('element_class', 'satellite')]['Mb'] == '0.020'
        # inputs without the pass-1 map are refused; a pass-1 catalogue missing a run is refused
        r = run('59_final_catalogue.py', pos + [os.path.join(t, 'bad'), '--overlays', O, '--unit-content', ucd], ok=False); assert r.returncode != 0
        wtsv(p1, c1[:2]); r = run('59_final_catalogue.py', pos + [os.path.join(t, 'bad2'), '--overlays', O, '--unit-content', ucd, '--family-v46-from', p1], ok=False)
        assert r.returncode != 0 and 'not in the pass-1 catalogue' in (r.stdout + r.stderr)


# ------------------------------------------------------------------ 59h
CAT_COLS = ['run_id', 'chrom', 'start0', 'end', 'bp', 'array_id', 'array_id_v46', 'family', 'family_v46', 'name_v46', 'unit_bp', 'n_conf', 'mean_identity_conf',
            'reverse_fraction', 'EDTA_overlap_fraction', 'putative_centromeric_array_L1', 'cen_candidate_ror', 'element_class', 'element_class_59b', 'gene_flag',
            'tier', 'seq_cluster', 'dominant_class', 'label_source', 'sequence_origin', 'unit_subtype', 'unresolved_cause']


def test_59h_same_id_shared_and_satellite_share():
    with tempfile.TemporaryDirectory() as t:
        cat = os.path.join(t, 'cat'); g59 = os.path.join(t, 'g59'); ann = os.path.join(t, 'ann'); dest = os.path.join(t, 'h')
        def row(i, f, bp, ec='satellite'):
            return dict(run_id=f'r{i}', chrom='chr1', start0=i * 100_000, end=i * 100_000 + bp, bp=bp, array_id=f'a{i}', array_id_v46=f'a{i}', family=f, family_v46=f, name_v46='',
                        unit_bp=100, n_conf=bp // 100, mean_identity_conf=95, reverse_fraction=0, EDTA_overlap_fraction=0, putative_centromeric_array_L1='no', cen_candidate_ror='no',
                        element_class=ec, element_class_59b=ec, gene_flag='none', tier='core', seq_cluster='none', dominant_class='C01', label_source='59g',
                        sequence_origin='none', unit_subtype='na', unresolved_cause='none')
        wtsv(os.path.join(cat, '59_catalogue_Gar.tsv'), [row(1, 'GarSat01', 6000), row(2, 'GarSat10', 3000), row(3, 'GarSat50', 1000, 'gene_array:tRNA')], CAT_COLS)
        wtsv(os.path.join(cat, '59_catalogue_Mac.tsv'), [row(1, 'MacSat01', 5000), row(2, 'GarSat10', 2000), row(3, 'MacSat50', 1000, 'gene_array:tRNA')], CAT_COLS)
        for G in ('Gar', 'Mac'):
            os.makedirs(os.path.join(ann, f'fClaHyb_{G}', f'fClaHyb_{G}_genome'), exist_ok=True)
            open(os.path.join(ann, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa.fai'), 'w').write('chr1\t1000000\t6\t60\t61\n')
            wtsv(os.path.join(g59, f'59g_unit_content_{G}.tsv'), [dict(family='x', unit_content_rule='satellite')])
        hc = ['family', 'ref_group', 'ref', 'identity', 'unit_frac', 'ref_cov']
        wtsv(os.path.join(g59, '59g_hits_Gar.tsv'), [dict(family='GarSat50', ref_group='SAT', ref='MacSat50', identity=0.95, unit_frac=0.9, ref_cov=0.9)], hc)
        wtsv(os.path.join(g59, '59g_hits_Mac.tsv'), [dict(family='MacSat50', ref_group='SAT', ref='GarSat50', identity=0.95, unit_frac=0.9, ref_cov=0.9)], hc)
        run('59h_family_metrics.py', [cat, g59, os.path.join(t, 'none'), os.path.join(t, 'none_{G}'), ann, dest])
        m = {r['family']: r for r in tsv(os.path.join(dest, '59h_family_metrics_Gar.tsv'))}
        assert m['GarSat10']['homolog_status'] == 'shared' and m['GarSat10']['homolog_basis'] == 'same_family_id' and m['GarSat10']['homolog_other_haplotype'] == 'GarSat10'
        assert m['GarSat01']['homolog_status'] == 'Gar_only' and m['GarSat50']['homolog_basis'] == 'unit_alignment'
        s = {r['haplotype']: r for r in tsv(os.path.join(dest, '59h_summary.tsv'))}
        assert s['Gar']['satellite_bp_share_shared'] == '33.3', s['Gar']            # 3000 / 9000 satellite bp (gene array GarSat50 excluded)
        assert s['Gar']['families_shared_by_same_id'] == '1' and s['Gar']['gene_array_bp'] == '1000'
        lib = [r for r in tsv(os.path.join(dest, '59h_library.tsv')) if r['family'] == 'GarSat10']
        assert lib[0]['homolog_identity'] == 'same_id' and lib[0]['reciprocal'] == 'yes'


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_') and callable(v): v(); print('ok', k)
