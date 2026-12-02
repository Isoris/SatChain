#!/usr/bin/env python3
"""g03_counterfactual.py (SatChain v5.0, gate g03 v3, 2026-12-02): the tables the 'counterfactual' rule of g03_classes.py reads.
Step 57 draws every window's shuffle from ONE seeded stream in file order and draws nothing for a window that is > 50 % N, so a masked
interval shifts the null of every window scanned after it. This tool tests that reading; it changes no stage output.
  H0  58 > 58b > 58c again on the run's scan table                              -> must equal the run's new 02 table (the gate compares)
  H1  the same on a HYBRID scan: every window that overlaps no masked interval takes the row of the baseline scan, every window that
      does takes the run row                                                     -> the candidates without the shift of the stream
  REPLAY  H0 and H1 alone cannot see an altered scan table (H0 would reproduce it). Therefore the stream is replayed on the FASTA
      (every draw of step 57, its own functions) and the scan row is recomputed for EVERY window under a place where H0 and H1 differ
      plus every --sample-th window of the genome: the run scan on the run FASTA and, when --prev-fasta is known, the baseline scan on the
      baseline FASTA. A replayed row that differs = the manifest says so and the gate uses the counterfactual for nothing.
      LIMIT: a scan window outside those places and outside the sample is not recomputed (--sample 1 recomputes all, about 1 h per genome).
Inputs: sc5 config of the call; baseline scan [inputs_excluding] scan; baseline FASTA [g03_classes] prev_fasta; masked intervals as g03_classes.
Outputs (--out, default {run}/g03cf/<G>): H0_02_new.tsv, H1_02_new.tsv, REPLAY.tsv, MANIFEST.json (size + sha256 of every input), cal58_H0/, cal58_H1/
Measured 2026-12-02: see the hand-back of lane L21 (minutes, below 500 MB per child process).
usage: g03_counterfactual.py <G> [--run-root DIR] [--out DIR] [--sample 1000] [--keep-hybrid]"""
import argparse, datetime, hashlib, importlib.util, json, os, subprocess, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import sc5
import g03_classes as GC


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def info(p): return dict(path=p, size=os.path.getsize(p), sha256=sha(p))


def scan_module():
    spec = importlib.util.spec_from_file_location('scan57', os.path.join(HERE, '57_genome_tandem_scan.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def hybrid(run_scan, prev_scan, mask, out):
    n = dict(prev=0, run=0)
    with open(run_scan) as fa, open(prev_scan) as fb, open(out, 'w', newline='\n') as fo:
        ha, hb = next(fa), next(fb)
        if ha != hb: raise SystemExit('g03_counterfactual: the two scan tables have different headers')
        fo.write(ha); ia, ib = iter(fa), iter(fb)
        while True:
            la, lb = next(ia, None), next(ib, None)
            if la is None and lb is None: break
            if la is None or lb is None: raise SystemExit('g03_counterfactual: the two scan tables have different numbers of windows')
            a, b = la.split('\t', 5), lb.split('\t', 5)
            if a[:4] != b[:4]: raise SystemExit(f'g03_counterfactual: window grids differ: {a[:4]} / {b[:4]}')
            if GC.masked_bp(mask, a[0], int(a[2]), int(a[3])): fo.write(la); n['run'] += 1
            else:
                if a[4] != b[4]: raise SystemExit(f'g03_counterfactual: N fraction differs outside the masked intervals: {a[:5]} / {b[:5]}')
                fo.write(lb); n['prev'] += 1
    return n


def chain(G, scandir, cal, out02, run):
    os.makedirs(cal, exist_ok=True); py = [sys.executable, '-B', '-P', '-X', 'utf8']; func = sc5.func_dir(G); fa = sc5.fasta(G); out = f'{run}/out'
    for c in ([f'{HERE}/58_scan_calibrate.py', G, scandir, func, out, f'{run}/run/hmm56_{G}', cal, '--null', 'lag7'],
              [f'{HERE}/58b_new_candidates.py', G, cal, func, out, fa],
              [f'{HERE}/58c_new_arrays_02format.py', G, f'{cal}/58b_new_candidates.bed', out02, '--route', 'chain_or_trf', '--trf-field', 'cover']):
        print('$ ' + ' '.join(c), flush=True); r = subprocess.run(py + c)
        if r.returncode: raise SystemExit(f'g03_counterfactual: exit {r.returncode}: {c[0]}')


def places(h0, h1):
    """{chrom: [(s, e)]} where H0 and H1 differ in a row (every field but the id)"""
    a, b = GC.rd(h0), GC.rd(h1); ka, kb = {GC._key(r) for r in a}, {GC._key(r) for r in b}; P = {}
    for r, k in [(r, kb) for r in a] + [(r, ka) for r in b]:
        if GC._key(r) not in k: P.setdefault(r['chrom'], []).append((int(r['start_0based']), int(r['end'])))
    return P


def fasta_chroms(fa):
    """one chromosome at a time (57 reads the whole genome; the content is the same)"""
    name, buf = None, []
    with open(fa, 'rb') as fh:
        for l in fh:
            if l.startswith(b'>'):
                if name: yield name, b''.join(buf)
                name = l[1:].split()[0].decode(); buf = []
            else: buf.append(l.rstrip())
    if name: yield name, b''.join(buf)


def replay(fa, scan, want, sample, label, rows):
    """the draws of step 57 over the FASTA; the row of every selected window against the scan table -> (selected, different)"""
    M = scan_module(); rng = np.random.default_rng(57); nsel = nbad = i = 0
    with open(scan) as fh:
        next(fh)
        for chrom, s in fasta_chroms(fa):
            c = M.CODE[np.frombuffer(s, dtype=np.uint8)]; W_ = want.get(chrom, ())
            for scale, W, lo, hi in (('small', 2000, 2, 1000), ('large', 10000, 1000, 5000)):
                hi_ = min(hi, W // 2); starts = list(range(0, max(1, len(c) - W + 1), W // 2))
                if len(c) > W and starts[-1] != len(c) - W: starts.append(len(c) - W)
                for st in starts:
                    w = c[st:st + W]; line = next(fh, '').rstrip('\n'); nf = float((w >= 4).mean()); i += 1
                    sel = i % sample == 0 or any(st < e and st + W > b for b, e in W_)
                    if nf > 0.5: got = f'{chrom}\t{scale}\t{st}\t{st + len(w)}\t{nf:.3f}\tNA\tNA\tNA\tNA'
                    else:
                        nn = np.flatnonzero(w < 4); perm = rng.permutation(len(nn))
                        if not sel: continue
                        w0 = w.copy(); w0[nn] = w[nn][perm]; h, nv, rec = M.hist(w, lo, hi_); h0, nv0, _ = M.hist(w0, lo, hi_)
                        ex = M.smooth(h, nv) - M.smooth(h0, nv0); ex[:max(2, lo)] = -1; j = int(np.argmax(ex)); e2 = float(ex[2 * j]) if 2 * j < len(ex) else float('nan')
                        got = f'{chrom}\t{scale}\t{st}\t{st + len(w)}\t{nf:.3f}\t{ex[j]:.4f}\t{j}\t{e2:.4f}\t{rec / max(1, nv):.4f}'
                    if sel:
                        nsel += 1
                        if got != line: nbad += 1; rows.append((label, line.replace('\t', ' '), got.replace('\t', ' ')))
        if next(fh, None) is not None: nbad += 1; rows.append((label, 'rows left over in the scan table', ''))
    return nsel, nbad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('G'); ap.add_argument('--run-root'); ap.add_argument('--out'); ap.add_argument('--sample', type=int, default=1000); ap.add_argument('--keep-hybrid', action='store_true')
    ap.add_argument('--scan-run', help='another run scan table (tests)')
    a = ap.parse_args(); G = a.G; run = (a.run_root or sc5.run_root()).replace('\\', '/'); t0 = datetime.datetime.now()
    S = sc5.settings(); X = S.get('g03_classes', {}); K = GC.gate_setup(sc5, G, run); out = (a.out or K['cf_dir']).replace('\\', '/'); os.makedirs(out, exist_ok=True)
    scan_run = a.scan_run or f'{run}/scan57/scan57_{G}_job0.tsv'; scan_prev = sc5._expand(S['inputs_excluding']['scan'][G], G); fa = sc5.fasta(G)
    pf = sc5._expand(X['prev_fasta'][G], G) if X.get('prev_fasta', {}).get(G) else None
    sd0, sd1 = f'{out}/scan57_H0', f'{out}/scan57_H1'; os.makedirs(sd0, exist_ok=True); os.makedirs(sd1, exist_ok=True)
    hy = f'{sd1}/scan57_{G}_job0.tsv'; n = hybrid(scan_run, scan_prev, K['mask'], hy); print('hybrid scan:', n, flush=True)
    if a.scan_run:
        import shutil; shutil.copyfile(scan_run, f'{sd0}/scan57_{G}_job0.tsv'); d0 = sd0
    else: d0 = f'{run}/scan57'
    h0, h1 = f'{out}/H0_02_new.tsv', f'{out}/H1_02_new.tsv'
    chain(G, d0, f'{out}/cal58_H0', h0, run); chain(G, sd1, f'{out}/cal58_H1', h1, run)
    P = places(h0, h1); rows = []
    r1 = replay(fa, scan_run, P, a.sample, 'run', rows); print('replay run scan (windows, different):', r1, flush=True)
    r2 = replay(pf, scan_prev, P, a.sample, 'baseline', rows) if pf and os.path.isfile(pf) else None; print('replay baseline scan:', r2, flush=True)
    GC.write_tsv(f'{out}/REPLAY.tsv', ['scan', 'row_in_table', 'row_replayed'], [dict(scan=x, row_in_table=y, row_replayed=z) for x, y, z in rows])
    man = dict(genome=G, made=f'{t0:%F %T}', minutes=round((datetime.datetime.now() - t0).total_seconds() / 60, 1), hybrid_rows=n, sample=a.sample,
               replay_run=dict(windows=r1[0], different=r1[1]), replay_baseline=dict(windows=r2[0], different=r2[1]) if r2 else 'not made: no baseline FASTA configured',
               inputs={k: info(v) for k, v in dict(scan_run=scan_run, scan_baseline=scan_prev, main02=f'{sc5.out_dir(G, run)}/02_satellite_arrays.tsv').items()},
               outputs={k: info(v) for k, v in dict(H0=h0, H1=h1).items()}, places=sum(len(v) for v in P.values()))
    json.dump(man, open(f'{out}/MANIFEST.json', 'w', encoding='utf-8'), indent=1)
    if not a.keep_hybrid: os.remove(hy)
    print(json.dumps({k: man[k] for k in ('minutes', 'replay_run', 'replay_baseline', 'places')}))
    return 0


if __name__ == '__main__':
    sys.exit(main())
