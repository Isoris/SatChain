#!/usr/bin/env python3
"""tests/compare_nonb_reference.py (SatChain v5.0, lane F6, 2026-11-30): READY, NOT YET RUN AGAINST A REFERENCE TOOL.
Every track of the non-B lane is implemented from the published rule and is not yet checked against its reference implementation
(non-B gfa, EMBOSS palindrome / einverted, g4hunterpy3, ZSeeker): installing or calling them needs the author's go. This script is
the comparison for the day a reference output exists. It installs nothing and calls no tool.

1  Write the test sequences and this lane's calls on them:
     python -B -P -X utf8 tests/compare_nonb_reference.py --write-fasta [--n 5] [--out-dir tests/fixtures]
   -> nonb_reference_test_sequences.fa  (the planted control sequences of nonb_controls.py: POS-, NEG-mutated, NEG-gap, NEG-truncated,
                                         NEG-dinucleotide-shuffle, NEG-random, low complexity; record name = kind-cell-track-index)
      nonb_reference_lane_calls.tsv     (sequence, track, start0, end0, strand, score: what nonb_detect.scan reports on them)
2  Run the reference tool on the FASTA yourself (e.g. non-B gfa: gfa -seq <fa> -out <prefix>; EMBOSS palindrome; ZSeeker; g4hunterpy3).
3  Compare one track with one reference file:
     python -B -P -X utf8 tests/compare_nonb_reference.py --reference FILE --track IR_gfa [--format auto|bed|gff|tsv] [--report OUT.tsv]
   Reference formats read (intervals only):
     bed   sequence, start0, end (0-based half-open)
     gff   GFF / GTF: sequence in column 1, start (1-based) column 4, end column 5
     tsv   a header line with a sequence-name column (Sequence_name | seqid | sequence | chrom | name | id) and start / stop columns
           (Start + Stop | start + end | start0 + end); starts are taken as 1-based unless the column is called start0
   Report, per sequence and summed: per-BASE agreement (bases called by both / by this lane only / by the reference only; Jaccard) and
   per-INTERVAL agreement (reference intervals with an identical interval here; with >= 50 % reciprocal overlap; unmatched; and the same
   seen from this lane). Sequences of the FASTA that the reference file never names count as "no reference call".
   The result belongs in the receipt of the track; a track is added to settings [nonb] reference_checked_tracks only by the author.
--selftest: this lane's calls written as a BED file must agree with themselves (Jaccard 1), and shifted by 3 nt must not."""
import argparse, collections, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import nonb_common as NB, nonb_detect as D, nonb_controls as CT
TAB = chr(9); NL = chr(10)


def sequences(n):
    """the control sequences, one record per distinct name"""
    seen = {}; p = NB.params()
    for track, kind, cell, name, seq, a, b in CT.control_sequences(p, n):
        seen.setdefault(name.replace(' ', '_').replace('/', '-'), seq)
    return seen


def lane_calls(seqs, track=None):
    out = collections.defaultdict(list); p = NB.params()
    for name, s in seqs.items():
        for c in D.scan(s, p)['cand']:
            if track is None or c['t'] == track: out[(name, c['t'])].append((c['s'], c['e'], c['d'], c['v']))
    return out


def read_fasta(path):
    d = {}; name = None
    for l in open(path, encoding='utf-8'):
        if l.startswith('>'): name = l[1:].split()[0]; d[name] = ''
        elif name: d[name] += l.strip()
    return d


def read_reference(path, fmt='auto'):
    """-> {sequence name: [(start0, end)]}"""
    out = collections.defaultdict(list); lines = [l.rstrip(NL).rstrip(chr(13)) for l in open(path, encoding='utf-8', errors='replace') if l.strip() and not l.startswith('##')]
    if fmt == 'auto': fmt = 'gff' if path.lower().endswith(('.gff', '.gff3', '.gtf')) else 'bed' if path.lower().endswith('.bed') else 'tsv'
    if fmt == 'bed':
        for l in lines:
            f = l.split(TAB)
            if len(f) >= 3 and not l.startswith(('#', 'track', 'browser')): out[f[0]].append((int(f[1]), int(f[2])))
    elif fmt == 'gff':
        for l in lines:
            f = l.split(TAB)
            if len(f) >= 5 and not l.startswith('#'): out[f[0]].append((int(f[3]) - 1, int(f[4])))
    else:
        head = [h.strip() for h in lines[0].lstrip('#').split(TAB)]; low = [h.lower() for h in head]
        ni = next((low.index(k) for k in ('sequence_name', 'seqid', 'sequence', 'chrom', 'name', 'id') if k in low), None); si = next((low.index(k) for k in ('start0', 'start') if k in low), None); ei = next((low.index(k) for k in ('stop', 'end') if k in low), None)
        if None in (ni, si, ei): sys.exit(f'!! {path}: no sequence / start / stop columns in the header {head}; use --format bed or gff')
        one = low[si] != 'start0'
        for l in lines[1:]:
            f = l.split(TAB)
            if len(f) > max(ni, si, ei): out[f[ni]].append((int(f[si]) - (1 if one else 0), int(f[ei])))
    return out


def compare(ours, ref, names):
    """ours / ref = {name: [(start0, end)]}. -> (per-sequence rows, totals)"""
    rows = []; tot = collections.Counter()
    for n in names:
        a = NB.merge_iv(ours.get(n, [])); b = NB.merge_iv(ref.get(n, [])); both = sum(NB.overlap_bp(b, s, e) for s, e in a); oa = sum(e - s for s, e in a); ob = sum(e - s for s, e in b)
        oi = sorted(set(ours.get(n, []))); ri = sorted(set(ref.get(n, [])))
        def match(x, others):
            if x in others: return 'identical'
            return 'overlap50' if any(min(x[1], y[1]) - max(x[0], y[0]) >= 0.5 * max(x[1] - x[0], y[1] - y[0]) for y in others) else 'unmatched'
        mr = collections.Counter(match(x, set(oi)) for x in ri); mo = collections.Counter(match(x, set(ri)) for x in oi)
        r = dict(sequence=n, bases_both=both, bases_lane_only=oa - both, bases_reference_only=ob - both, jaccard='' if oa + ob - both == 0 else f'{both / (oa + ob - both):.4f}', lane_intervals=len(oi), reference_intervals=len(ri),
                 reference_identical=mr['identical'], reference_overlap50=mr['overlap50'], reference_unmatched=mr['unmatched'], lane_identical=mo['identical'], lane_overlap50=mo['overlap50'], lane_unmatched=mo['unmatched'],
                 agreement='both_none' if not oi and not ri else 'identical' if oi == ri else 'differs')
        rows.append(r)
        for k, v in r.items():
            if isinstance(v, int): tot[k] += v
        tot['sequences'] += 1; tot['sequences_' + r['agreement']] += 1
    u = tot['bases_both'] + tot['bases_lane_only'] + tot['bases_reference_only']; tot['jaccard'] = round(tot['bases_both'] / u, 4) if u else ''
    return rows, tot


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--write-fasta', action='store_true'); ap.add_argument('--n', type=int, default=5); ap.add_argument('--out-dir', default=os.path.join(HERE, 'fixtures')); ap.add_argument('--fasta', default='')
    ap.add_argument('--reference', default=''); ap.add_argument('--track', default=''); ap.add_argument('--format', default='auto', choices=['auto', 'bed', 'gff', 'tsv']); ap.add_argument('--report', default=''); ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args(); fa = a.fasta or os.path.join(a.out_dir, 'nonb_reference_test_sequences.fa')
    if a.write_fasta:
        os.makedirs(a.out_dir, exist_ok=True); seqs = sequences(a.n); calls = lane_calls(seqs)
        with open(fa, 'w', encoding='ascii', newline=NL) as fh:
            for n, s in seqs.items(): fh.write(f'>{n}' + NL + NL.join(s[i:i + 80] for i in range(0, len(s), 80)) + NL)
        cp = os.path.join(a.out_dir, 'nonb_reference_lane_calls.tsv')
        with open(cp, 'w', encoding='utf-8', newline=NL) as fh:
            fh.write(f'# calls of {NB.TOOL} {NB.TOOL_VERSION}, parameter set {NB.parameter_set()}, on nonb_reference_test_sequences.fa (planted control sequences; fixtures, not project data)' + NL)
            fh.write(TAB.join(['sequence', 'track', 'start0', 'end0', 'strand', 'score']) + NL)
            for (n, t), v in sorted(calls.items()):
                for s, e, d, sc in v: fh.write(TAB.join(map(str, (n, t, s, e, d, sc))) + NL)
        print(f'-> {fa}: {len(seqs)} sequences ({sum(map(len, seqs.values()))} nt); {cp}: {sum(len(v) for v in calls.values())} calls of {len({t for _, t in calls})} tracks; parameter set {NB.parameter_set()}'); return
    if a.selftest:
        seqs = sequences(2); ours = collections.defaultdict(list)
        for (n, t), v in lane_calls(seqs, 'IR_gfa').items(): ours[n] += [(s, e) for s, e, d, sc in v]
        _, t1 = compare(ours, ours, list(seqs)); _, t2 = compare(ours, {n: [(s + 3, e + 3) for s, e in v] for n, v in ours.items()}, list(seqs))
        ok = t1['jaccard'] == 1.0 and t1['sequences_differs'] == 0 and t2['jaccard'] < 1.0 and t2['reference_identical'] == 0
        print(('PASS' if ok else 'FAIL') + f' selftest: identical input Jaccard {t1["jaccard"]} ({t1["sequences"]} sequences, {t1["lane_intervals"]} intervals); shifted by 3 nt Jaccard {t2["jaccard"]}, identical intervals {t2["reference_identical"]}'); sys.exit(0 if ok else 1)
    if not a.reference or not a.track: ap.error('give --write-fasta, --selftest, or --reference FILE --track TRACK')
    if a.track not in NB.track_names(): sys.exit(f'!! unknown track {a.track}; tracks: {", ".join(NB.track_names())}')
    if not os.path.exists(fa): sys.exit(f'!! {fa} absent: run --write-fasta first (the reference tool must have read the same file)')
    seqs = read_fasta(fa); ours = collections.defaultdict(list)
    for (n, t), v in lane_calls(seqs, a.track).items(): ours[n] += [(s, e) for s, e, d, sc in v]
    ref = read_reference(a.reference, a.format); unknown = sorted(set(ref) - set(seqs)); rows, tot = compare(ours, ref, list(seqs))
    print(f'track {a.track} ({NB.parameter_set()}) against {a.reference}: {tot["sequences"]} sequences; identical call sets {tot["sequences_identical"]}, both none {tot["sequences_both_none"]}, differ {tot["sequences_differs"]}')
    print(f'per base: both {tot["bases_both"]}, this lane only {tot["bases_lane_only"]}, reference only {tot["bases_reference_only"]}, Jaccard {tot["jaccard"]}')
    print(f'per interval: reference {tot["reference_intervals"]} (identical here {tot["reference_identical"]}, >= 50 % overlap {tot["reference_overlap50"]}, unmatched {tot["reference_unmatched"]}); this lane {tot["lane_intervals"]} (identical {tot["lane_identical"]}, overlap {tot["lane_overlap50"]}, unmatched {tot["lane_unmatched"]})')
    if unknown: print(f'NOTE {len(unknown)} sequence names of the reference file are not in the FASTA (e.g. {unknown[:3]}): not compared')
    if a.report:
        with open(a.report, 'w', encoding='utf-8', newline=NL) as fh:
            fh.write(f'# comparison of track {a.track} ({NB.TOOL} {NB.TOOL_VERSION}, {NB.parameter_set()}) with the reference output {a.reference}; fixture sequences' + NL); fh.write(TAB.join(rows[0]) + NL)
            for r in rows: fh.write(TAB.join(str(v) for v in r.values()) + NL)
        print(f'-> {a.report}')


if __name__ == '__main__':
    main()
