"""make_inputs_excluding.py (SatChain v5.0, 2026-11-29): the pinned inputs of a genome WITHOUT the rows that lie in excluded intervals
(an assembly interval that was masked or that the analyses exclude, e.g. a confirmed assembly duplicate).

Why: the inputs of record (candidate arrays, scan windows, characterised intervals, seeds) were made on the deposited assembly. When an
interval of that assembly is masked (coordinates unchanged), every pinned row inside it describes sequence that is no longer there. This
tool writes a second input set beside the first; it never edits the inputs of record.

Rule: a row is removed when its interval overlaps an excluded interval by at least 1 bp (a row that spans the boundary is removed
too and listed as boundary_spanning: its coordinates cannot be kept and it is not cut here; the next run finds what is left of it only if
the candidate stages are run again on the masked FASTA). Files without coordinates are copied unchanged; an id list keeps the ids
that still exist.

    python tools/make_inputs_excluding.py                      self-test on a synthetic input set (no argument, no project file)
    python tools/make_inputs_excluding.py --plan               what would be written, from config/settings.toml [inputs_excluding]
    python tools/make_inputs_excluding.py --apply              write it
    python tools/make_inputs_excluding.py --apply --src <inputs dir> --out <dir> --exclude a.bed b.bed --genomes Gar Mac [--scan Gar=<scan57.tsv>]

Outputs in <out>: <G>/<same file names>, EXCLUDED_MANIFEST.tsv (per file: rows in, kept, removed, boundary-spanning),
EXCLUDED_ROWS.tsv (every removed row: file, id, chrom, start, end, excluded interval), INPUTS_MD5.txt, EXCLUDE_USED.bed."""
import argparse, bisect, collections, csv, hashlib, os, shutil, sys, tempfile

# file -> (kind, chrom column, start column, end column, id column); bed = no header, columns by index
SPEC = {'02_satellite_arrays.sat.tsv': ('tsv', 'chrom', 'start_0based', 'end', 'array_id'),
        '02_satellite_arrays.new.tsv': ('tsv', 'chrom', 'start_0based', 'end', 'array_id'),
        '36_characterized_intervals.bed': ('bed', 0, 1, 2, 3),
        'seeds_v2_{G}.tsv': ('tsv', 'chrom', 'stretch_start', 'stretch_end', 'array_id'),
        'arrays_to_rerun_{G}.txt': ('ids', None, None, None, None),
        '04_satellite_family_consensuses.v45.fa': ('copy', None, None, None, None),
        '56_hmm_params.v49.tsv': ('copy', None, None, None, None)}
SCAN = ('tsv', 'chrom', 'start', 'end', None)      # scan57_<G>_job0.tsv (given with --scan, it lives outside the inputs folder)


def read_bed(paths):
    iv = collections.defaultdict(list)
    for p in paths:
        for l in open(p, encoding='utf-8'):
            if l.startswith('#') or not l.strip(): continue
            f = l.rstrip('\n').split('\t'); iv[f[0]].append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else f'{f[0]}:{f[1]}-{f[2]}'))
    out = {}
    for c, v in iv.items():                                   # merge overlapping / abutting intervals; the name of the first is kept
        v.sort(); m = [list(v[0])]
        for s, e, n in v[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e, n])
        out[c] = [tuple(x) for x in m]
    return out


def hit(iv, chrom, s, e):
    """(excluded interval name, spans its boundary) when [s, e) overlaps an excluded interval of chrom, else None"""
    v = iv.get(chrom)
    if not v or e <= s: return None
    i = bisect.bisect_left(v, (e,)) - 1                       # last interval starting before e
    if i >= 0 and v[i][1] > s: return v[i][2], not (v[i][0] <= s and e <= v[i][1])
    return None


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def filter_table(src, dst, spec, iv, removed, label):
    kind, cc, sc, ec, ic = spec; n = k = b = 0; gone = set()
    with open(src, encoding='utf-8', newline='') as fi, open(dst, 'w', encoding='utf-8', newline='') as fo:
        head = None
        for line in fi:
            if kind == 'tsv' and head is None:
                head = line.rstrip('\r\n').split('\t'); ci, si, ei = head.index(cc), head.index(sc), head.index(ec); ii = head.index(ic) if ic else None
                fo.write(line); continue
            if kind == 'bed': ci, si, ei, ii = cc, sc, ec, ic
            if not line.strip() or line.startswith('#'): fo.write(line); continue
            f = line.rstrip('\r\n').split('\t'); n += 1
            h = hit(iv, f[ci], int(float(f[si])), int(float(f[ei])))
            if h is None: fo.write(line); k += 1; continue
            rid = f[ii] if ii is not None and ii < len(f) else ''
            if rid: gone.add(rid.split('|')[0])
            b += h[1]; removed.append(dict(file=label, id=rid, chrom=f[ci], start=f[si], end=f[ei], excluded_interval=h[0], boundary_spanning='yes' if h[1] else 'no'))
    return dict(file=label, rows_in=n, rows_kept=k, rows_removed=n - k, boundary_spanning=b), gone


def build(src, out, exclude, genomes, scans=None):
    iv = read_bed(exclude); os.makedirs(out, exist_ok=True); man = []; removed = []
    with open(os.path.join(out, 'EXCLUDE_USED.bed'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('# merged excluded intervals used by make_inputs_excluding.py (BED, 0-based half-open); sources: ' + ' ; '.join(os.path.abspath(p) for p in exclude) + '\n')
        for c in sorted(iv):
            for s, e, n in iv[c]: fh.write(f'{c}\t{s}\t{e}\t{n}\n')
    for G in genomes:
        os.makedirs(os.path.join(out, G), exist_ok=True); gone = set(); later = []
        for name, spec in SPEC.items():
            fn = name.replace('{G}', G); s = os.path.join(src, G, fn); d = os.path.join(out, G, fn)
            if not os.path.exists(s): man.append(dict(file=f'{G}/{fn}', rows_in='', rows_kept='', rows_removed='', boundary_spanning='', note='absent in the source set')); continue
            if spec[0] == 'copy': shutil.copyfile(s, d); man.append(dict(file=f'{G}/{fn}', rows_in='', rows_kept='', rows_removed='', boundary_spanning='', note='no coordinates: copied unchanged (made on the unmasked assembly)'))
            elif spec[0] == 'ids': later.append((fn, s, d))
            else:
                m, g = filter_table(s, d, spec, iv, removed, f'{G}/{fn}'); gone |= g; man.append(dict(m, note=''))
        for fn, s, d in later:                                 # id lists: keep the ids that were not removed from a coordinate table
            ids = [l.strip() for l in open(s, encoding='utf-8') if l.strip()]; keep = [i for i in ids if i not in gone]
            open(d, 'w', encoding='utf-8', newline='\n').write(''.join(i + '\n' for i in keep))
            man.append(dict(file=f'{G}/{fn}', rows_in=len(ids), rows_kept=len(keep), rows_removed=len(ids) - len(keep), boundary_spanning='', note='ids of arrays removed above'))
        if scans and scans.get(G):
            fn = os.path.basename(scans[G]); m, _ = filter_table(scans[G], os.path.join(out, G, fn), SCAN, iv, removed, f'{G}/{fn}'); man.append(dict(m, note='scan windows (source outside the inputs folder)'))
    cols = ['file', 'rows_in', 'rows_kept', 'rows_removed', 'boundary_spanning', 'note']
    with open(os.path.join(out, 'EXCLUDED_MANIFEST.tsv'), 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(man)
    with open(os.path.join(out, 'EXCLUDED_ROWS.tsv'), 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, ['file', 'id', 'chrom', 'start', 'end', 'excluded_interval', 'boundary_spanning'], delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(removed)
    with open(os.path.join(out, 'INPUTS_MD5.txt'), 'w', encoding='utf-8', newline='\n') as fh:
        for G in genomes:
            for fn in sorted(os.listdir(os.path.join(out, G))): fh.write(f'{md5(os.path.join(out, G, fn))} *{G}/{fn}\n')
    return man, removed


def selftest():
    D = tempfile.mkdtemp(prefix='inputs_excluding_'); src = os.path.join(D, 'src'); out = os.path.join(D, 'out'); os.makedirs(os.path.join(src, 'T'))
    w = lambda n, t: open(os.path.join(src, 'T', n), 'w', encoding='utf-8', newline='\n').write(t)
    w('02_satellite_arrays.sat.tsv', 'array_id\tchrom\tstart_0based\tend\tx\nA1\tc1\t0\t900\t.\nA2\tc1\t950\t1200\t.\nA3\tc1\t1500\t1800\t.\nA4\tc1\t2000\t2500\t.\nA5\tc2\t1500\t1800\t.\n')
    w('02_satellite_arrays.new.tsv', 'array_id\tchrom\tstart_0based\tend\nN1\tc1\t1999\t2001\nN2\tc1\t1000\t1001\n')
    w('36_characterized_intervals.bed', 'c1\t100\t200\tA1|run1\t9\t+\nc1\t1600\t1700\tA3|run1\t9\t+\n')
    w('seeds_v2_T.tsv', 'array_id\tunit\tunit_bp\tchrom\tstretch_start\tstretch_end\nN2\tAC\t2\tc1\t1000\t1001\nA1\tAC\t2\tc1\t10\t20\n')
    w('arrays_to_rerun_T.txt', 'A1\nA3\nN2\n'); w('04_satellite_family_consensuses.v45.fa', '>f\nACGT\n')
    scan = os.path.join(D, 'scan57_T_job0.tsv'); open(scan, 'w', encoding='utf-8', newline='\n').write('chrom\tscale\tstart\tend\nc1\tsmall\t0\t1000\nc1\tsmall\t1000\t2000\nc1\tsmall\t2000\t3000\n')
    bed = os.path.join(D, 'x.bed'); open(bed, 'w', encoding='utf-8', newline='\n').write('# test\nc1\t1000\t2000\tdup1\nc1\t1900\t2000\tdup1b\n')
    man, rem = build(src, out, [bed], ['T'], {'T': scan}); M = {m['file']: m for m in man}; R = {(r['file'].split('/')[1], r['id']) for r in rem}
    a = M['T/02_satellite_arrays.sat.tsv']; assert (a['rows_in'], a['rows_kept'], a['rows_removed'], a['boundary_spanning']) == (5, 3, 2, 1), a   # POS- A2 spans the start, A3 inside; NEG- A1 before, A4 starts at the end (half-open), A5 other chromosome
    assert ('02_satellite_arrays.sat.tsv', 'A2') in R and ('02_satellite_arrays.sat.tsv', 'A3') in R and not any(i == 'A4' or i == 'A5' or i == 'A1' for f, i in R if f.startswith('02_satellite_arrays.sat'))
    n = M['T/02_satellite_arrays.new.tsv']; assert n['rows_removed'] == 2 and n['boundary_spanning'] == 1                                        # N1 overlaps the last base only; N2 the first base
    assert M['T/36_characterized_intervals.bed']['rows_removed'] == 1 and M['T/seeds_v2_T.tsv']['rows_removed'] == 1
    assert open(os.path.join(out, 'T', 'arrays_to_rerun_T.txt')).read() == 'A1\n' and M['T/scan57_T_job0.tsv']['rows_kept'] == 2
    assert open(os.path.join(out, 'T', '04_satellite_family_consensuses.v45.fa')).read() == '>f\nACGT\n' and M['T/56_hmm_params.v49.tsv']['note'].startswith('absent')
    assert open(os.path.join(src, 'T', '02_satellite_arrays.sat.tsv')).read().count('\n') == 6                                                   # the source set is untouched
    assert len(open(os.path.join(out, 'INPUTS_MD5.txt')).read().splitlines()) == 7 and 'c1\t1000\t2000\tdup1' in open(os.path.join(out, 'EXCLUDE_USED.bed')).read()
    man2, _ = build(src, out, [bed], ['T'], {'T': scan}); assert man2 == man                                                                     # deterministic, rerun safe
    assert hit(read_bed([bed]), 'c1', 2000, 2100) is None and hit(read_bed([bed]), 'c1', 999, 1000) is None and hit(read_bed([bed]), 'c1', 1200, 1300) == ('dup1', False)
    shutil.rmtree(D); print('make_inputs_excluding: self-test passed (synthetic input set)')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--plan', action='store_true'); ap.add_argument('--apply', action='store_true'); ap.add_argument('--src'); ap.add_argument('--out')
    ap.add_argument('--exclude', nargs='+'); ap.add_argument('--genomes', nargs='+'); ap.add_argument('--scan', nargs='*', default=[], help='G=path of the scan57 table of that genome')
    a = ap.parse_args()
    if not (a.plan or a.apply): return selftest()
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code')); import sc5
    S = sc5.settings().get('inputs_excluding', {})
    src = a.src or S.get('src', ''); out = a.out or S.get('out', ''); exclude = a.exclude or S.get('exclude', []); genomes = a.genomes or S.get('genomes', [])
    scans = dict(x.split('=', 1) for x in a.scan) or S.get('scan', {})
    miss = [k for k, v in (('src', src), ('out', out), ('exclude', exclude), ('genomes', genomes)) if not v]
    if miss: sys.exit('not set (option or config/settings.toml [inputs_excluding]): ' + ', '.join(miss))
    bad = [p for p in [src] + list(exclude) + list(scans.values()) if not os.path.exists(p)]
    if bad: sys.exit('not found: ' + ' ; '.join(bad))
    print(f'source inputs {src}\noutput        {out}\nexcluded      {" ; ".join(exclude)}\ngenomes       {" ".join(genomes)}\nscan tables   {scans or "none"}')
    for c, v in sorted(read_bed(exclude).items()):
        for s, e, n in v: print(f'  excluded {c}:{s}-{e} ({e - s:,} bp) {n}')
    if not a.apply: print('--plan: nothing written; run with --apply'); return
    if os.path.abspath(out) == os.path.abspath(src): sys.exit('the output folder is the source folder: refused (the inputs of record are never edited)')
    man, rem = build(src, out, exclude, genomes, scans)
    for m in man: print(f"  {m['file']}: in {m['rows_in']} kept {m['rows_kept']} removed {m['rows_removed']} boundary-spanning {m['boundary_spanning']} {m['note']}")
    print(f'{len(rem)} rows removed; see {out}/EXCLUDED_MANIFEST.tsv and EXCLUDED_ROWS.tsv')


if __name__ == '__main__': main()
