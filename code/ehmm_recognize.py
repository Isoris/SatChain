"""ehmm_recognize.py (2026-11-22) - READY, NOT RUN: genome-wide E-family recognition (spec v1.1 step 4) with the released library,
to be run only after the v4.9b catalogue is finished. No arguments: inputs are discovered.
  library  = <lane>/library/LIBRARY_INDEX.tsv, families with status PASS or PROVISIONAL and an existing <FAM>_v1.hmm (md5 checked)
  blocks   = the v4.9b compound catalogue: first match of C:/satchain_v4.9b_2026-11-22/**/catalogue/catalogue_all.tsv (genome, motif,
             block, chrom, start0, end); only blocks of the family's motif (AC) and genome are scanned
  genome   = F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_<G>/fClaHyb_<G>_genome/fClaHyb_<G>_LG.fa
Per block, both strands: multi-hit Viterbi (ehmm_core.Scorer.scan_seq), each segment rescored as core +- 40 bp with the copy-centred
single-hit log-odds; kept when >= the family threshold stored in the model; one bp bookkeeping rule as in the preview (core bases ->
family; envelope-only bases -> adjacent tract; overlaps between strands / families -> higher score keeps the bases). Predictions are
never added to training data. Output: <lane>/RESULTS_v49b/E_recognition_v49b_<date>.tsv (+ run log). Refuses to start when no family is
released or the catalogue is missing (chain still running).
usage: python -I F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_family_HMM_library_2026-11-22/code/ehmm_recognize.py"""
import sys, os, site, glob, csv, datetime
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
import ehmm_core as H
LANE = os.path.dirname(HERE); LIB = f'{LANE}/library'; ROOT = 'C:/satchain_v4.9b_2026-11-22'; WFLK = 40

if __name__ == '__main__':
    idx = [r for r in csv.DictReader(open(f'{LIB}/LIBRARY_INDEX.tsv'), delimiter='\t') if r['status'] in ('PASS', 'PROVISIONAL') and r['hmm_file'] not in ('', '-')]
    if not idx: sys.exit('no released family in LIBRARY_INDEX.tsv (PASS / PROVISIONAL): nothing to recognise')
    cat = sorted(glob.glob(f'{ROOT}/**/catalogue/catalogue_all.tsv', recursive=True))
    if not cat: sys.exit(f'v4.9b catalogue not found under {ROOT} (chain still running?)')
    from satutils import io
    blocks = list(csv.DictReader((l for l in open(cat[0]) if not l.startswith('#')), delimiter='\t'))
    out_dir = f'{LANE}/RESULTS_v49b'; os.makedirs(out_dir, exist_ok=True); calls = []
    for r in idx:
        assert H.md5(f'{LIB}/{r["hmm_file"]}') == r['md5_hmm'], f'md5 mismatch {r["hmm_file"]}'
        prof, meta = H.read_model(f'{LIB}/{r["hmm_file"]}'); S = H.Scorer(prof); tau = float(meta['threshold_bits']); G = r['genome']
        FA = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
        for b in blocks:
            if b['genome'] != G or b['motif'] != r['family'].split('_')[1]: continue
            lo = max(0, int(b['start0']) - 60); seq = FA.get(b['chrom'], lo, int(b['end']) + 60); n = len(seq)
            for strand in '+-':
                s = seq if strand == '+' else H.rc(seq)
                for es, ee, cs, ce in S.scan_seq(s):
                    w0, w1 = max(0, cs - WFLK), min(n, ce + WFLK); ctr = (cs - w0, ce - w0); bits = S.score(s[w0:w1], centre=ctr)['bits']
                    if bits < tau: continue
                    bd = S.boundaries(s[w0:w1], ctr); v = bd['viterbi']; c0, c1 = w0 + v['core'][0], w0 + v['core'][1]; e0, e1 = w0 + v['env'][0], w0 + v['env'][1]
                    g = (lambda p, q: (lo + p, lo + q)) if strand == '+' else (lambda p, q: (lo + n - q, lo + n - p))
                    calls.append(dict(family=r['family'], version=r['version'], genome=G, block=b['block'], chrom=b['chrom'], strand=strand, core=g(c0, c1), env=g(e0, e1), bits=round(float(bits), 2),
                                      core_start_ci95_bp=bd['core_start']['ci_width'], core_end_ci95_bp=bd['core_end']['ci_width']))
    calls.sort(key=lambda c: -c['bits']); kept = []
    for c in calls:
        c['bookkeeping'] = 'dropped: overlaps a higher-scoring call' if any(c['genome'] == k['genome'] and c['chrom'] == k['chrom'] and c['core'][0] < k['core'][1] and k['core'][0] < c['core'][1] for k in kept) else 'kept'
        if c['bookkeeping'] == 'kept': kept.append(c)
    path = f'{out_dir}/E_recognition_v49b_{datetime.date.today().isoformat()}.tsv'
    with open(path, 'w', newline='\n') as fh:
        fh.write('family\tversion\tgenome\tblock\tchrom\tstrand\tcore_start0\tcore_end\tenv_start0\tenv_end\tbits\tcore_start_ci95_bp\tcore_end_ci95_bp\tbookkeeping\n')
        for c in calls: fh.write('\t'.join(str(x) for x in (c['family'], c['version'], c['genome'], c['block'], c['chrom'], c['strand'], *c['core'], *c['env'], c['bits'], c['core_start_ci95_bp'], c['core_end_ci95_bp'], c['bookkeeping'])) + '\n')
    print('written', path, len(kept), 'calls kept')
