#!/usr/bin/env python3
"""
01_trf_calls_extended.py

Runs TRF and keeps EVERY field. v1 collapsed TRF output to six columns and
discarded motif, percent identity, percent indels and composition.

Memory: TRF's -ngs stream carries the FULL ARRAY SEQUENCE as field 15, so a
repeat-rich chromosome emits hundreds of MB to GB of text. This reads the stream
line by line and never holds it, never stores field 15, and writes each
chromosome to its own part file so a crash resumes at the chromosome that failed
rather than at the start of the genome.

TRF .dat fields after the header line:
  start end period copies consensus_size pct_match pct_indel score
  pctA pctC pctG pctT entropy consensus_seq array_seq
"""
import argparse, subprocess, os, sys, csv, re, shutil, tempfile, gc

TRF_PARAMS = "2 7 7 80 10 50 2000"
HDR = ['repeat_id','chrom','start_0based','end','array_length_bp','period_bp',
       'consensus_length_bp','copy_number','percent_identity','percent_indels',
       'trf_score','percent_A','percent_C','percent_G','percent_T','AT_percent',
       'sequence_entropy','motif_sequence','repeat_class','strand','strand_status',
       'source_tool','tool_version','run_parameters','run_id','coordinate_system','qc_flag']


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep installed-version capture; compare TRF parameter profiles and pin executable+parameter provenance.
def trf_version():
    try:
        o = subprocess.run(['trf', '-v'], capture_output=True, text=True).stdout
        m = re.search(r'([\d.]+)', o)
        return m.group(1) if m else 'unknown'
    except Exception:
        return 'unknown'


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Retain indexed per-chromosome traversal; compare against samtools faidx and verify coordinate equality.
def fasta_index(path):
    """(name, byte_offset, byte_length) per record, without loading the file"""
    recs = []
    with open(path, 'rb') as fh:
        name, start = None, None
        pos = 0
        for line in fh:
            if line.startswith(b'>'):
                if name is not None:
                    recs.append((name, start, pos - start))
                name = line[1:].split()[0].decode()
                start = pos + len(line)
            pos += len(line)
        if name is not None:
            recs.append((name, start, pos - start))
    return recs


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep chromosome extraction; benchmark against pyfaidx/faidx and enforce assembly checksum.
def read_record(path, offset, length):
    with open(path, 'rb') as fh:
        fh.seek(offset)
        return fh.read(length).replace(b'\n', b'').replace(b'\r', b'').decode().upper()


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep period-defined screening categories descriptive; compare primitive-period tests, never equate size with family.
def classify(p):
    return 'microsatellite' if p <= 6 else ('minisatellite' if p <= 60 else 'satellite')


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Retain full-field TRF; fan out parameter sweeps and compare interval recall, split/merge, false harmonics.
# FIX v4.5.1: one self-contained call per chromosome (own temp dir, own sequence
# read) so --threads chromosomes can run concurrently. Part files carry a LOCAL
# placeholder ID; genome-wide repeat_ids are assigned at merge time in FASTA
# order, which reproduces the serial v4.4 numbering exactly.
def run_one(genome, chrom, off, ln, tag, ver, run_id, part_path):
    tmp = tempfile.mkdtemp(prefix='trf_')
    try:
        seq = read_record(genome, off, ln)
        L = len(seq)
        fa = os.path.join(tmp, 'chunk.fa')
        with open(fa, 'w') as fh:
            fh.write(f'>{chrom}\n')
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i+60] + '\n')
        del seq; gc.collect()
        n, rc = _trf_stream(fa, tmp, ver, run_id, part_path)
        return chrom, n, L, rc
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _trf_stream(fa, tmp, ver, run_id, part_path):
    cmd = ['trf', fa] + TRF_PARAMS.split() + ['-h', '-d', '-ngs']
    n = 0
    tmp_part = part_path + '.partial'
    with open(tmp_part, 'w', newline='') as out:
        w = csv.writer(out, delimiter='\t', lineterminator='\n')
        # stream, never buffer
        proc = subprocess.Popen(cmd, cwd=tmp, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, text=True, bufsize=1)
        cur = None
        for line in proc.stdout:
            if line.startswith('@'):
                cur = line[1:].split()[0]
                continue
            f = line.split(maxsplit=14)      # cap the split: field 15 stays untouched
            if len(f) < 14 or cur is None:
                continue
            try:
                st, en = int(f[0]) - 1, int(f[1])
                period = int(f[2]); copies = float(f[3]); cons_len = int(f[4])
                pid = float(f[5]); pind = float(f[6]); score = int(f[7])
                pA, pC, pG, pT = (float(x) for x in f[8:12])
                ent = float(f[12]); motif = f[13].strip()
            except ValueError:
                continue
            n += 1
            w.writerow([f'LOCAL{n:09d}', cur, st, en, en - st, period, cons_len,
                        f'{copies:.1f}', f'{pid:.1f}', f'{pind:.1f}', score,
                        f'{pA:.2f}', f'{pC:.2f}', f'{pG:.2f}', f'{pT:.2f}',
                        f'{pA + pT:.2f}', f'{ent:.2f}', motif, classify(period),
                        '.', 'not_tested', 'trf', ver, TRF_PARAMS, run_id,
                        'BED 0-based half-open', 'PASS'])
        proc.stdout.close()
        rc = proc.wait()
    # TRF 4.x exit status is not a success flag (it can return a non-zero count);
    # a crash shows up as a signal (rc < 0). Empty output on a long chromosome is
    # caught by the caller.
    if rc < 0:
        os.remove(tmp_part)
        raise RuntimeError(f'trf killed by signal {-rc} on {fa}')
    if n == 0 and os.path.getsize(fa) > 1_000_000:
        os.remove(tmp_part)                  # audit #2: never cache an empty part for a real chromosome
        raise RuntimeError(f'TRF produced no calls on a >1 Mb sequence ({fa}); part not cached')
    os.replace(tmp_part, part_path)          # atomic: a part file exists only if complete
    return n, rc


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Treat all TRF calls as immutable source evidence; compare counts per chromosome before array arbitration.
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1)
    a = ap.parse_args()
    run_id = os.environ.get('RUN_ID', 'na')
    ver = trf_version()

    parts = os.path.join(a.out, '01_trf_parts')
    os.makedirs(parts, exist_ok=True)
    outp = os.path.join(a.out, '01_trf_calls_extended.tsv')

    recs = fasta_index(a.genome)
    # FIX v4.5.1 (audit #2): cached parts are valid only for the same genome
    # (record names + byte extents), TRF parameters and TRF version. Anything
    # else parks the parts directory as *.stale and recomputes.
    import hashlib, json
    fp = hashlib.sha256(json.dumps({'recs': recs, 'params': TRF_PARAMS, 'trf': ver,
                                    'genome_bytes': os.path.getsize(a.genome)}, sort_keys=True).encode()).hexdigest()
    fpf = os.path.join(parts, 'PARTS_FINGERPRINT')
    if os.path.exists(fpf) and open(fpf).read().strip() != fp:
        stale = parts + '.stale'
        if os.path.exists(stale): shutil.rmtree(stale, ignore_errors=True)
        os.replace(parts, stale); os.makedirs(parts)
        print('    cached TRF parts belong to a different genome/parameters/version: parked as 01_trf_parts.stale')
    elif not os.path.exists(fpf) and any(f.endswith('.tsv') for f in os.listdir(parts)):
        print('    cached TRF parts have no fingerprint (pre-v4.5.1 run); accepted and stamped')
    with open(fpf, 'w') as fh: fh.write(fp + '\n')
    nthr = max(1, a.threads)
    print(f'    {len(recs)} sequences; per-chromosome parts in {parts}; '
          f'{nthr} concurrent TRF process(es)')
    todo = []
    for i, (chrom, off, ln) in enumerate(recs, 1):
        safe = re.sub(r'[^A-Za-z0-9._-]', '_', chrom)
        pp = os.path.join(parts, f'{safe}.tsv')
        if os.path.exists(pp):
            with open(pp) as fh:
                have = sum(1 for _ in fh)
            print(f'    [{i}/{len(recs)}] {chrom}: cached, {have} calls', flush=True)
            continue
        todo.append((chrom, off, ln, pp))
    # longest first, so a big chromosome does not end up running alone at the end
    todo.sort(key=lambda t: -t[2])
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(max_workers=nthr) as ex:
        futs = [ex.submit(run_one, a.genome, c, o, l, a.tag, ver, run_id, pp)
                for c, o, l, pp in todo]
        for k, fu in enumerate(as_completed(futs), 1):
            chrom, n, L, rc = fu.result()
            print(f'    [{k}/{len(todo)}] {chrom} ({L:,} bp): {n} calls (trf rc={rc})',
                  flush=True)
            if n == 0 and L > 1_000_000:
                raise RuntimeError(f'TRF produced no calls on {chrom} ({L:,} bp)')

    total = 0
    tmp_out = outp + '.partial'
    with open(tmp_out, 'w', newline='') as out:
        out.write('\t'.join(HDR) + '\n')
        for chrom, _, _ in recs:
            safe = re.sub(r'[^A-Za-z0-9._-]', '_', chrom)
            pp = os.path.join(parts, f'{safe}.tsv')
            if not os.path.exists(pp):
                raise RuntimeError(f'missing TRF part for {chrom}: {pp}')
            with open(pp) as fh:
                for line in fh:
                    total += 1
                    # genome-wide ID in FASTA order == the serial v4.4 numbering
                    out.write(f'{a.tag}_TR{total:08d}' + line[line.index('\t'):])
    os.replace(tmp_out, outp)
    print(f'    wrote {total:,} TRF calls -> {outp}')
    print(f'    (part files kept for restart; delete {parts} to force a full re-run)')


if __name__ == '__main__':
    main()
