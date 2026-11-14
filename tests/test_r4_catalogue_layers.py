"""Synthetic tests for the review R4 fixes (2026-11-10) in 59c_te_layer.py, 59d_family_names.py and 59e_interruptions.py.
Runs both ways:  python -E -P tests/test_r4_catalogue_layers.py   and   python -P -m pytest tests/test_r4_catalogue_layers.py -q.
All data are synthetic, written to a temp dir; nothing real is read. Known truths:
  59e  a 10-kb interruption sitting inside a 400-kb gene that starts 300 kb before it is 100 % intron (the old fixed 200-kb look-back
       saw no gene and called it 'unannotated'); --intrinsic-cut 0.30 = 0.3; a cut absent from 59c is refused.
  59c  an EDTA label on every copy is intrinsic, a 1-kb TE between copies is an insertion; step-54 known-TE members overlapping a run
       edge are clipped at both ends; SATCHAIN_59C_CARRY=bogus is refused.
  59d  a family whose runs carry seq_cluster C2.1, C2.1, none (in that order) gets C2.1 in the tiers table (was the last run's 'none')."""
import os, sys, csv, gzip, tempfile, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.join(HERE, '..', 'satchain')


def run(script, args, env=None, ok=True):
    e = dict(os.environ); e.update(env or {})
    r = subprocess.run([sys.executable, '-E', '-P', os.path.join(SC, script)] + [str(x) for x in args], capture_output=True, text=True, env=e)
    if ok: assert r.returncode == 0, f'{script} failed:\n{r.stdout[-1500:]}\n{r.stderr[-3000:]}'
    return r


def tsv(p): return list(csv.DictReader(open(p), delimiter='\t'))


def wtsv(p, rows, cols):
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)


def wgz(p, lines):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with gzip.open(p, 'wt') as fh: fh.write(''.join(l + '\n' for l in lines))


def world(d, G='Gar'):
    """FUNC folder (EDTA, LiftOn, empty GMATA_SSR), step-54 folder; chromosome chr1."""
    F = os.path.join(d, 'func'); I = os.path.join(d, 'ins54'); os.makedirs(I, exist_ok=True)
    edta = ['chr1\tEDTA\tLTR_retrotransposon\t5001\t6000\t.\t+\t.\tID=te1;classification=LTR/Gypsy',          # 1 kb TE inside run r1
            'chr1\tEDTA\tSatellite\t1001\t9000\t.\t+\t.\tID=sat1;classification=Satellite/Sat']               # EDTA calls the satellite itself
    wgz(os.path.join(F, f'fClaHyb_{G}_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'), edta)
    genes = ['chr1\tLiftOn\tgene\t700001\t1100000\t.\t+\t.\tID=g1',                                     # 400-kb gene, starts 300 kb before the gap
             'chr1\tLiftOn\texon\t700001\t700500\t.\t+\t.\tParent=t1', 'chr1\tLiftOn\texon\t1099501\t1100000\t.\t+\t.\tParent=t1']
    wgz(os.path.join(F, f'fClaHyb_{G}_genes_lifton', f'fClaHyb_{G}.lifton.sorted.gff3.gz'), genes)
    os.makedirs(os.path.join(F, f'fClaHyb_{G}_TR', 'GMATA_SSR'), exist_ok=True)
    wtsv(os.path.join(I, '54c_ins_families_classified.tsv'), [{'family': 'INSF0001', 'class': 'known_TE'}], ['family', 'class'])
    wtsv(os.path.join(I, '54b_ins_members.tsv'), [], ['family', 'ins_id', 'is_rep', 'degree'])
    return F, I


CAT = ['run_id', 'chrom', 'start0', 'end', 'bp', 'source', 'array_id', 'array_id_v46', 'family', 'family_v46', 'unit_bp', 'n_conf', 'element_class',
       'carried_from', 'seq_cluster', 'dominant_class']


def test_59e_long_gene_lookback_and_cut():
    d = tempfile.mkdtemp(); F, I = world(d); C = os.path.join(d, 'cat'); os.makedirs(C)
    runs = [dict(run_id='r1', chrom='chr1', start0=990000, end=1000000, bp=10000, source='existing', array_id='A1', array_id_v46='A1', family='GarSat01',
                 family_v46='GarSat01', unit_bp=200, n_conf=40, element_class='satellite', carried_from='none', seq_cluster='none', dominant_class='C01'),
            dict(run_id='r2', chrom='chr1', start0=1010000, end=1020000, bp=10000, source='existing', array_id='A1', array_id_v46='A1', family='GarSat01',
                 family_v46='GarSat01', unit_bp=200, n_conf=40, element_class='satellite', carried_from='none', seq_cluster='none', dominant_class='C01')]
    wtsv(os.path.join(C, '59_catalogue_Gar.tsv'), runs, CAT)
    te = [{'run_id': r['run_id'], **{f'intrinsic_labels_{c}': 'none' for c in ('0.2', '0.3', '0.5')}} for r in runs]
    wtsv(os.path.join(C, '59c_te_Gar.tsv'), te, ['run_id', 'intrinsic_labels_0.2', 'intrinsic_labels_0.3', 'intrinsic_labels_0.5'])
    run('59e_interruptions.py', ['Gar', C, F, I, '--intrinsic-cut', '0.30'])
    out = tsv(os.path.join(C, '59e_interruptions_Gar.tsv'))
    assert len(out) == 1 and out[0]['bp'] == '10000', out
    assert float(out[0]['intron_frac']) == 1.0 and out[0]['class'] == 'other:intron', out[0]     # v4.7 code: intron_frac 0, 'unannotated'
    r = run('59e_interruptions.py', ['Gar', C, F, I, '--intrinsic-cut', '0.4', '--suffix', '_x'], ok=False)
    assert r.returncode != 0 and 'not in 59c' in (r.stderr + r.stdout)


def test_59c_carry_and_rule_check():
    d = tempfile.mkdtemp(); F, I = world(d); C = os.path.join(d, 'cat'); os.makedirs(C)
    OUT = os.path.join(d, 'out'); S = os.path.join(OUT, 'fClaHyb_Gar_satellites'); os.makedirs(S)
    cols = ['array_id', 'genomic_start_0based', 'genomic_end', 'best_alignment_identity', 'complete_or_truncated']
    cop = [dict(array_id='A1', genomic_start_0based=s, genomic_end=s + 200, best_alignment_identity=95, complete_or_truncated='complete')
           for s in list(range(1000, 5000, 200)) + list(range(6000, 9000, 200))]
    wtsv(os.path.join(S, '03_monomer_copies.tsv'), cop, cols)
    wtsv(os.path.join(I, '54b_ins_members.tsv'), [dict(family='INSF0001', ins_id='Gar|A1|chr1:900-1100', is_rep=1, degree=1),      # reaches in from the left
                                                 dict(family='INSF0001', ins_id='Gar|A1|chr1:8950-9100', is_rep=0, degree=1)],    # reaches out at the right
         ['family', 'ins_id', 'is_rep', 'degree'])
    cat = os.path.join(C, '59_catalogue_Gar.tsv')
    wtsv(cat, [dict(run_id='r1', chrom='chr1', start0=1000, end=9000, bp=8000, source='existing', array_id='A1', array_id_v46='A1', family='GarSat01',
                    family_v46='GarSat01', unit_bp=200, n_conf=len(cop), element_class='satellite', carried_from='none', seq_cluster='none', dominant_class='C01')], CAT)
    run('59c_te_layer.py', ['Gar', cat, OUT, '-', F, I, C])
    r = tsv(os.path.join(C, '59c_te_Gar.tsv'))[0]
    assert r['intrinsic_labels_0.3'] == 'Satellite/Sat', r                 # the label on every copy describes the satellite
    assert r['TE_insert_bp_0.3'] == '1000' and r['TE_insert_n_0.3'] == '1', r
    assert r['EDTA_overlap_bp'] == '8000', r
    assert r['missed_TE_insertions_54'] == '2' and r['missed_TE_bp_54'] == '150', r       # 100 + 50 bp, both clipped to the run (v4.7: 1 / 50)
    bad = run('59c_te_layer.py', ['Gar', cat, OUT, '-', F, I, os.path.join(d, 'bad')], env={'SATCHAIN_59C_CARRY': 'bogus'}, ok=False)
    assert bad.returncode != 0 and 'copy or min' in bad.stderr


def test_59d_seq_cluster_majority():
    d = tempfile.mkdtemp(); C = os.path.join(d, 'cat'); os.makedirs(C)
    rows = []
    for i, (fam, sc, bp) in enumerate((('GarSat01', 'C2.1', 5000), ('GarSat01', 'C2.1', 4000), ('GarSat01', 'none', 3000), ('GarSat02', 'none', 1000))):
        rows.append(dict(run_id=f'r{i}', chrom='chr1', start0=i * 10000, end=i * 10000 + bp, bp=bp, source='existing', array_id=f'A{i}', array_id_v46=f'A{i}',
                         family=fam, family_v46=fam, unit_bp=200 + i, n_conf=10, element_class='satellite', carried_from='none', seq_cluster=sc, dominant_class='C01'))
    wtsv(os.path.join(C, '59_catalogue_Gar.tsv'), rows, CAT)
    o = run('59d_family_names.py', ['Gar', C, '-']).stdout
    t = {r['family']: r for r in tsv(os.path.join(C, '59_family_tiers_Gar.tsv'))}
    assert t['GarSat01']['seq_cluster'] == 'C2.1' and t['GarSat02']['seq_cluster'] == 'none', t
    n = {r['family_v46']: r for r in tsv(os.path.join(C, '59d_names_Gar.tsv'))}
    assert n['GarSat01']['name_v46'] == 'CgaSat001-201' and n['GarSat01']['bp'] == '12000', n   # median unit of 200/201/202 = 201
    assert '(in the catalogue: 0)' in o


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_') and callable(f): f(); print('ok', k)
