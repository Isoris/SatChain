#!/usr/bin/env python3
"""genome_denominators.py (SatChain v5.0; NEW 2026-11-30, lane WIRING; decision PR5 item 3, recheck S7: "genome-context denominators have
no producer"): the assembly denominators of ONE genome, per chromosome and for the genome, from the FASTA index and the N runs of the
FASTA (the gap BED written by stage prep_genome: in fClaHyb v1.0.2 the two masked LG15 intervals are N, so they are in it).

OUTPUTS
  <out>                    genome, name, bp, definition, source, assembly  -- the table sat_profiles.py --denominators reads (genome, name, bp)
      assembly_bp                            sum of the sequence lengths of the .fai
      non_N_bp                               assembly_bp minus the UNION of the N intervals (overlapping rows counted once; a zero-length
                                             row is a contig join or a chromosome end and holds 0 bp)
      non_N_bp_outside_excluded_intervals    only with --exclude-bed: non_N_bp minus the non-N bp inside the excluded assembly intervals
                                             (0 bp removed when those intervals are already N, as in v1.0.2: then it equals non_N_bp)
  <out stem>_by_chrom.tsv  genome, chrom, length_bp, N_bp, non_N_bp, n_N_intervals, n_zero_length_rows, excluded_bp, excluded_non_N_bp,
                           non_N_bp_outside_excluded_intervals, N_bp_counted_in_fasta (with --count-n-from-fasta)
NOT WRITTEN HERE: the annotated-repeat denominator of PR5 item 3 (a): it is the union coverage of the composition report (satdna_report),
which runs later in the chain. No number is estimated: every value is a count.
STOPS (exit 2, nothing written) when the .fai or the gap BED is absent or empty of sequences, when a gap row names a sequence that is
not in the .fai, lies beyond its end or has end < start, when the per-chromosome values do not add up to the genome values, and, with
--count-n-from-fasta, when the N count of the FASTA differs from the BED on any chromosome (the BED is then not of this FASTA).
usage: genome_denominators.py --genome G --fai <fa.fai> --gaps <bed> --out <tsv> [--exclude-bed <bed>] [--count-n-from-fasta <fa>] [--assembly <label>]"""
import argparse, collections, os, sys
TAB = '\t'


def die(msg): print('!! genome_denominators: ' + msg, file=sys.stderr); sys.exit(2)


def read_fai(path):
    if not os.path.isfile(path): die(f'{path} is absent (the FASTA index of stage prep_genome / genome). Nothing was written.')
    L = collections.OrderedDict()
    for l in open(path, encoding='utf-8'):
        f = l.rstrip('\n').split(TAB)
        if len(f) >= 2 and f[0]: L[f[0]] = int(f[1])
    if not L: die(f'{path} lists no sequence. Nothing was written.')
    return L


def read_bed(path, lens, what, strict=True):
    """{chrom: [(start0, end)]} + number of zero-length rows per chromosome. strict: a row outside the .fai stops the run"""
    if not os.path.isfile(path): die(f'{path} is absent ({what}). Nothing was written.')
    iv = collections.defaultdict(list); zero = collections.Counter(); n = 0
    for k, l in enumerate(open(path, encoding='utf-8'), 1):
        if not l.strip() or l.startswith(('#', 'track', 'browser')): continue
        f = l.rstrip('\n').rstrip('\r').split(TAB)
        if len(f) < 3: die(f'{path} line {k}: fewer than 3 columns')
        c, s, e = f[0], int(f[1]), int(f[2]); n += 1
        if c not in lens:
            if strict: die(f'{path} line {k}: sequence {c} is not in the .fai: the {what} is not of this FASTA')
            continue
        if e < s or s < 0 or e > lens[c]: die(f'{path} line {k}: interval {c}:{s}-{e} is outside the sequence (length {lens[c]}) or reversed')
        if e == s: zero[c] += 1
        else: iv[c].append((s, e))
    return iv, zero, n


def union(v):
    out = []
    for s, e in sorted(v):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def bp(v): return sum(e - s for s, e in v)


def inter_bp(a, b):
    """bp shared by two sorted, merged interval lists"""
    i = j = n = 0
    while i < len(a) and j < len(b):
        lo = max(a[i][0], b[j][0]); hi = min(a[i][1], b[j][1])
        if hi > lo: n += hi - lo
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return n


def count_n(fasta, lens):
    """N / n per sequence, read once in binary (lower case = soft mask, not N)"""
    if not os.path.isfile(fasta): die(f'{fasta} is absent (--count-n-from-fasta). Nothing was written.')
    out = collections.Counter(); cur = None
    with open(fasta, 'rb') as fh:
        for line in fh:
            if line[:1] == b'>': cur = line[1:].split()[0].decode(); continue
            if cur is not None: out[cur] += line.count(b'N') + line.count(b'n')
    miss = [c for c in lens if c not in out and lens[c]]
    if miss: die(f'{fasta}: sequences of the .fai absent from the FASTA: {miss[:5]}')
    return out


def compute(G, fai, gaps, exclude='', fasta='', assembly=''):
    lens = read_fai(fai); N, zero, nrow = read_bed(gaps, lens, 'gap BED of the genome')
    X = read_bed(exclude, lens, 'excluded-interval BED', strict=False)[0] if exclude else None
    cn = count_n(fasta, lens) if fasta else None
    rows = []; bad = []
    for c, L in lens.items():
        nu = union(N.get(c, [])); nb = bp(nu); r = dict(genome=G, chrom=c, length_bp=L, N_bp=nb, non_N_bp=L - nb, n_N_intervals=len(nu), n_zero_length_rows=zero.get(c, 0))
        if X is not None:
            xu = union(X.get(c, [])); xb = bp(xu); xn = xb - inter_bp(xu, nu); r.update(excluded_bp=xb, excluded_non_N_bp=xn, non_N_bp_outside_excluded_intervals=L - nb - xn)
        if cn is not None:
            r['N_bp_counted_in_fasta'] = cn.get(c, 0)
            if cn.get(c, 0) != nb: bad.append(f'{c}: BED {nb} bp, FASTA {cn.get(c, 0)} bp')
        rows.append(r)
    if bad: die(f'{G}: the N bp of the gap BED differ from the N counted in the FASTA on {len(bad)} sequence(s) ({"; ".join(bad[:4])}): the gap BED is not of this FASTA. Nothing was written.')
    A = sum(r['length_bp'] for r in rows); NN = sum(r['non_N_bp'] for r in rows); src = f'{os.path.basename(fai)} + {os.path.basename(gaps)} ({nrow} rows)' + (' + N recounted in the FASTA (equal)' if cn is not None else '')
    den = [dict(genome=G, name='assembly_bp', bp=A, definition='sum of the sequence lengths of the FASTA index', source=os.path.basename(fai), assembly=assembly),
           dict(genome=G, name='non_N_bp', bp=NN, definition='assembly_bp minus the union of the N intervals of the FASTA (masked intervals included)', source=src, assembly=assembly)]
    if X is not None:
        den.append(dict(genome=G, name='non_N_bp_outside_excluded_intervals', bp=sum(r['non_N_bp_outside_excluded_intervals'] for r in rows),
                        definition=f'non_N_bp minus the non-N bp inside the excluded assembly intervals ({sum(r["excluded_non_N_bp"] for r in rows)} bp removed; {sum(r["excluded_bp"] for r in rows)} bp listed)', source=src + ' + ' + os.path.basename(exclude), assembly=assembly))
    if A != sum(lens.values()) or NN != A - sum(r['N_bp'] for r in rows) or NN <= 0: die(f'{G}: per-chromosome values do not add up to the genome values (assembly {A}, non-N {NN}). Nothing was written.')
    return den, rows


def write(path, cols, rows, comments):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + '\n')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--genome', required=True); ap.add_argument('--fai', required=True); ap.add_argument('--gaps', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--exclude-bed', default=''); ap.add_argument('--count-n-from-fasta', default=''); ap.add_argument('--assembly', default='')
    a = ap.parse_args(argv)
    den, rows = compute(a.genome, a.fai, a.gaps, a.exclude_bed, a.count_n_from_fasta, a.assembly)
    by = a.out[:-4] + '_by_chrom.tsv' if a.out.endswith('.tsv') else a.out + '_by_chrom.tsv'
    write(a.out, ['genome', 'name', 'bp', 'definition', 'source', 'assembly'], den, [f'{a.genome}: assembly denominators (genome_denominators.py; decision PR5 item 3). Counts, no estimate. Coordinates 0-based half-open.'])
    write(by, [c for c in ('genome', 'chrom', 'length_bp', 'N_bp', 'non_N_bp', 'n_N_intervals', 'n_zero_length_rows', 'excluded_bp', 'excluded_non_N_bp', 'non_N_bp_outside_excluded_intervals', 'N_bp_counted_in_fasta') if c in rows[0]], rows,
          [f'{a.genome}: the same per sequence; the rows add up to the genome rows of {os.path.basename(a.out)}'])
    os.replace(by + '.tmp', by); os.replace(a.out + '.tmp', a.out)
    print(f'{a.genome}: ' + '; '.join(f'{d["name"]} {d["bp"]}' for d in den) + f'; {len(rows)} sequences -> {a.out}', flush=True)


if __name__ == '__main__':
    main()
