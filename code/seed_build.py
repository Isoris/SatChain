#!/usr/bin/env python3
"""seed_build.py (SatChain v5.0, 2026-12-04, lane WL45 L09; author decision WL45.SEEDS.TARGETED_S03 of 4 Dec 2026): the step-03
detector seed table of a run, built from the detector scan of THAT run (stage seeds_build).

Before this file the builder existed only as two inline commands of 21 Nov 2026 (never saved); the v4.9 tables it wrote were then
carried into later runs and re-keyed by coordinate (stage seeds_rekey). The rules below are those two commands, rule for rule
(reconstruction and evidence: lane WL45 L08); on the v4.9 inputs this module writes the v4.9 tables byte for byte
(tests/test_seed_build.py).

INPUTS   detector scan (detector_scan_<G>.tsv.gz of stage detector), the two step-02 array tables of the run (main set and new
         set), the genome FASTA with its .fai (stretch sequence only). No family, consensus or library is read.
RULES    every threshold is a key of config/settings.toml [seed_build]; none has a default in this file.
  1 stretch filter   a detector stretch is kept when primitive_bp >= min_primitive_bp, copies >= min_copies,
                     length >= min_stretch_bp, adj_copy_identity >= min_adj_copy_identity, its unit holds no N, and the best
                     share of unit positions equal to the base p positions later (p = 1..motif_max_bp) is < max_motif_share.
                     A row with a non-numeric value in one of the four fields is skipped (counted).
  2 containment      the stretch becomes a seed row of EVERY array, of either table, that contains the WHOLE stretch
                     (array start <= stretch start and stretch end <= array end). Overlap without containment gives no row.
                     One stretch inside two arrays gives two rows.
  3 one unit once    per array: rows sorted descending by (stretch_bp, unit, chrom, start, end); a unit is dropped when an
                     already kept unit of the array has a length within dedup_length_tolerance of it and a circular identity
                     >= dedup_min_circular_identity (edlib, the unit placed in the doubled kept unit).
  4 size bounds      after rule 3, rows with unit_bp_min <= unit_bp <= unit_bp_max are written (the order 3 then 4 matters: a
                     unit outside the bounds can remove a unit inside them).
  5 stretch_seq      FASTA[stretch_start : min(stretch_end, stretch_start + stretch_seq_max_bp)], upper case.
OUTPUT   array_id, unit, unit_bp, chrom, stretch_start, stretch_end, stretch_bp, stretch_seq (the seeds_v2 layout read by
         step 03 through SATCHAIN_SEED_UNITS); tab separated, LF line ends. Order: arrays in the order in which the detector
         table (genome order) first puts a stretch in them, the arrays of one chromosome by (start, end, id); within an array
         by rule 3. No random step, no set or hash order: the same inputs give the same bytes.

DIFFERENCE FROM seeds_rekey {execution version}: the rekeyseeds command gives each row of an older table to the SMALLEST array
that contains the stretch, so a stretch inside two arrays leaves one of them without that seed (cfg L run of 3 Dec 2026: 69 Gar and
53 Mac arrays with another seed list). Rule 2 here gives the row to every containing array. seeds_rekey is kept unchanged for the
runs that set seeds_source; for new runs it is superseded by this stage.

usage:  python seed_build.py --genome G [--detector F] [--arrays SAT.tsv NEW.tsv] [--fasta FA] [--out F] [--out-all-units F]
        Arguments left out are taken from the config (genome key seeds_detector, the 02 tables and the FASTA of the run,
        <run>/seeds/<G>/seeds_built.tsv). --out-all-units also writes the table before rule 4, without stretch_seq.
Python API (tests): build(detector, array_tables, params) -> (rows, counts); write_v2(rows, fasta, out, params)."""
import argparse, collections, csv, gzip, math, os, sys

csv.field_size_limit(1 << 30)
SECTION = 'seed_build'
KEYS = {'min_primitive_bp': int, 'min_copies': float, 'min_stretch_bp': int, 'min_adj_copy_identity': float, 'motif_max_bp': int, 'max_motif_share': float,
        'dedup_length_tolerance': float, 'dedup_min_circular_identity': float, 'unit_bp_min': int, 'unit_bp_max': int, 'stretch_seq_max_bp': int}
# 2026-12-04, lane WL45 L13 (verifier condition C3): allowed range of each key = (low, high or None, low is exclusive, text). A percent
# above 100 or a share above 1 can never be reached, so the rule it belongs to would be off without a message; such a value is refused.
RANGES = {'min_primitive_bp': (1, None, False, '>= 1'), 'min_copies': (0, None, True, '> 0'), 'min_stretch_bp': (1, None, False, '>= 1'),
          'min_adj_copy_identity': (0, 100, False, '0-100 %'), 'motif_max_bp': (1, None, False, '>= 1'), 'max_motif_share': (0, 1, True, '> 0 and <= 1'),
          'dedup_length_tolerance': (0, 1, False, '0-1'), 'dedup_min_circular_identity': (0, 100, False, '0-100 %'), 'unit_bp_min': (1, None, False, '>= 1'),
          'unit_bp_max': (1, None, False, '>= 1'), 'stretch_seq_max_bp': (1, None, False, '>= 1')}
COLS_ALL = ['array_id', 'unit', 'unit_bp', 'chrom', 'stretch_start', 'stretch_end', 'stretch_bp']
COLS_V2 = COLS_ALL + ['stretch_seq']
DET_COLS = ('chrom', 'start', 'end', 'length', 'primitive_bp', 'copies', 'adj_copy_identity', 'unit')
ARR_COLS = ('array_id', 'chrom', 'start_0based', 'end')


def params_from(section):
    """the [seed_build] table -> checked dict. Every key must be there and no other key may be: a threshold is never guessed."""
    if not isinstance(section, dict): raise KeyError(f'config/settings.toml has no [{SECTION}] section')
    miss = [k for k in KEYS if k not in section]; extra = [k for k in section if k not in KEYS]
    if miss: raise KeyError(f'[{SECTION}] lacks: {", ".join(miss)}')
    if extra: raise KeyError(f'[{SECTION}] has unknown key(s): {", ".join(extra)}')
    p = {}
    for k, typ in KEYS.items():
        v = section[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)): raise ValueError(f'[{SECTION}] {k} = {v!r}: a {"whole " if typ is int else ""}number is needed')
        if not math.isfinite(v): raise ValueError(f'[{SECTION}] {k} = {v!r}: nan and inf are refused (a threshold that compares false with everything would switch a rule off silently)')      # 2026-12-04, lane WL45 L13 (verifier condition C3)
        if typ is int and int(v) != v: raise ValueError(f'[{SECTION}] {k} = {v!r}: a whole number is needed')
        p[k] = typ(v)
    if p['motif_max_bp'] < 1 or p['unit_bp_min'] > p['unit_bp_max'] or p['stretch_seq_max_bp'] < 1: raise ValueError(f'[{SECTION}]: motif_max_bp >= 1, unit_bp_min <= unit_bp_max and stretch_seq_max_bp >= 1 are needed')
    bad = [f'{k} = {p[k]:g} (allowed: {txt})' for k, (lo, hi, lo_open, txt) in RANGES.items() if not ((p[k] > lo if lo_open else p[k] >= lo) and (hi is None or p[k] <= hi))]
    if bad: raise ValueError(f'[{SECTION}] value(s) outside the allowed range: ' + '; '.join(bad))
    return p


def load_params():
    import sc5
    return params_from(sc5.settings().get(SECTION))


def motif_share(s, max_p):
    """best share of positions i with s[i] == s[i + p], p = 1..max_p (1.0 for a unit that is a pure p-bp motif)"""
    b = 0.0
    for p in range(1, max_p + 1):
        if len(s) > p: b = max(b, sum(1 for i in range(len(s) - p) if s[i] == s[i + p]) / (len(s) - p))
    return b


def circular_identity(a, b):
    """percent identity of unit a placed anywhere in the doubled unit b (rotation free; one strand)"""
    import edlib
    return 100 * (1 - edlib.align(a, b + b, mode='HW')['editDistance'] / len(a))


def read_arrays(array_tables):
    """{chrom: [(start, end, array_id)] sorted} from the step-02 tables (main set, new set)"""
    arr = collections.defaultdict(list)
    for p in array_tables:
        with open(p, newline='', encoding='utf-8') as fh:
            rd = csv.DictReader(fh, delimiter='\t'); miss = [c for c in ARR_COLS if c not in (rd.fieldnames or [])]
            if miss: raise ValueError(f'{p}: column(s) {", ".join(miss)} absent (a step-02 array table is needed)')
            for r in rd: arr[r['chrom']].append((int(r['start_0based']), int(r['end']), r['array_id']))
    for c in arr: arr[c].sort()
    return arr


def build(detector, array_tables, params):
    """rules 1-3 -> ([(array_id, unit, unit_bp, chrom, stretch_start, stretch_end, stretch_bp)], counts)"""
    P = params; arr = read_arrays(array_tables); rows = collections.defaultdict(list)
    n = collections.Counter(arrays=sum(len(v) for v in arr.values()))
    op = gzip.open if str(detector).endswith('.gz') else open
    with op(detector, 'rt', encoding='utf-8', newline='') as fh:
        rd = csv.DictReader(fh, delimiter='\t'); miss = [c for c in DET_COLS if c not in (rd.fieldnames or [])]
        if miss: raise ValueError(f'{detector}: column(s) {", ".join(miss)} absent (a detector scan table is needed)')
        for r in rd:
            n['detector_rows'] += 1; u = r['unit'].upper()
            try:
                if int(r['primitive_bp']) < P['min_primitive_bp'] or float(r['copies']) < P['min_copies'] or int(r['length']) < P['min_stretch_bp'] \
                        or float(r['adj_copy_identity']) < P['min_adj_copy_identity']: n['dropped_thresholds'] += 1; continue
            except ValueError: n['dropped_non_numeric'] += 1; continue
            if not u: n['dropped_empty_unit'] += 1; continue
            if 'N' in u: n['dropped_N_in_unit'] += 1; continue
            if motif_share(u, P['motif_max_bp']) >= P['max_motif_share']: n['dropped_motif_share'] += 1; continue
            s, e = int(r['start']), int(r['end']); hit = 0
            for a0, a1, aid in arr.get(r['chrom'], ()):
                if a0 <= s and e <= a1: rows[aid].append((e - s, u, r['chrom'], s, e)); hit += 1
            n['stretches_passing_filter'] += 1; n['stretch_array_rows'] += hit
            n['stretches_in_no_array' if hit == 0 else 'stretches_in_one_array' if hit == 1 else 'stretches_in_two_or_more_arrays'] += 1
    out = []
    for aid, v in rows.items():
        kept = []
        for L, u, ch, s, e in sorted(v, reverse=True):
            if any(abs(len(u) - len(k)) <= P['dedup_length_tolerance'] * len(k) and circular_identity(u, k) >= P['dedup_min_circular_identity'] for k, _ in kept):
                n['dropped_same_unit_in_array'] += 1; continue
            kept.append((u, (ch, s, e, L)))
        for u, (ch, s, e, L) in kept: out.append((aid, u, len(u), ch, s, e, L))
    n['seed_rows_all_units'] = len(out); n['arrays_with_seed_all_units'] = len({r[0] for r in out})
    return out, n


class Faidx:
    """sequence by coordinates through the .fai (the FASTA is not loaded)"""
    def __init__(self, fa):
        if not os.path.isfile(fa + '.fai'): raise FileNotFoundError(f'{fa}.fai is absent (stage genome writes it)')
        self.fh = open(fa, 'rb'); self.idx = {}
        with open(fa + '.fai', encoding='utf-8') as fi:
            for l in fi:
                f = l.rstrip('\r\n').split('\t')
                if len(f) >= 5: self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))

    def get(self, c, s, e):
        ln, off, lb, lw = self.idx[c]; e = min(e, ln)
        if e <= s: return ''
        a = off + (s // lb) * lw + s % lb; b = off + ((e - 1) // lb) * lw + (e - 1) % lb
        self.fh.seek(a); return self.fh.read(b - a + 1).replace(b'\n', b'').replace(b'\r', b'').decode()

    def close(self): self.fh.close()


def _write(path, cols, lines):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True); tmp = path + '.tmp'
    with open(tmp, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for l in lines: fh.write('\t'.join(map(str, l)) + '\n')
    os.replace(tmp, path)


def write_all_units(rows, out): _write(out, COLS_ALL, rows)


def write_v2(rows, fasta, out, params):
    """rules 4-5 -> number of rows written"""
    F = Faidx(fasta); lines = []
    try:
        for r in rows:
            if not params['unit_bp_min'] <= r[2] <= params['unit_bp_max']: continue
            s = r[4]; lines.append(tuple(r) + (F.get(r[3], s, min(r[5], s + params['stretch_seq_max_bp'])).upper(),))
    finally: F.close()
    _write(out, COLS_V2, lines)
    return len(lines)


def main():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import sc5
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--detector'); ap.add_argument('--arrays', nargs=2, metavar=('SAT', 'NEW')); ap.add_argument('--fasta')
    ap.add_argument('--out'); ap.add_argument('--out-all-units')
    a = ap.parse_args(); G = a.genome; P = load_params()
    det = a.detector or sc5.g(G, 'seeds_detector', None) or f'{sc5.run_root()}/epath/detector/detector_scan_{G}.tsv.gz'
    arrays = a.arrays or [f'{sc5.out_dir(G)}/02_satellite_arrays.tsv', f'{sc5.new_dir(G)}/02_satellite_arrays.tsv']
    fasta = a.fasta or sc5.fasta(G); out = a.out or f'{sc5.run_root()}/seeds/{G}/seeds_built.tsv'
    for p in [det, fasta] + list(arrays):
        if not os.path.isfile(p): sys.exit(f'!! seed_build: input {p} is absent (nothing written)')
    print(f'seed_build {G}\n   detector {det}\n   arrays   {arrays[0]}\n            {arrays[1]}\n   fasta    {fasta}\n   [{SECTION}] ' + ', '.join(f'{k} = {P[k]:g}' for k in KEYS), flush=True)
    rows, n = build(det, arrays, P)
    if a.out_all_units: write_all_units(rows, a.out_all_units)
    k = write_v2(rows, fasta, out, P); ids = {r[0] for r in rows if P['unit_bp_min'] <= r[2] <= P['unit_bp_max']}
    for key in ('arrays', 'detector_rows', 'dropped_thresholds', 'dropped_non_numeric', 'dropped_empty_unit', 'dropped_N_in_unit', 'dropped_motif_share', 'stretches_passing_filter', 'stretches_in_no_array',
                'stretches_in_one_array', 'stretches_in_two_or_more_arrays', 'stretch_array_rows', 'dropped_same_unit_in_array', 'seed_rows_all_units', 'arrays_with_seed_all_units'):
        print(f'   {key:<34}{n[key]}')
    print(f'   {"seed_rows_written":<34}{k}  (unit {P["unit_bp_min"]}-{P["unit_bp_max"]} bp) in {len(ids)} arrays -> {out}')
    try: used = sc5.g(G, 'seeds', '')
    except KeyError: used = ''
    if os.path.normcase(os.path.normpath(used or '.')) != os.path.normcase(os.path.normpath(out)):
        print(f'   NOTE genome key seeds of {G} is "{used}": step 03 reads THAT file, not the table written here')
    return 0


if __name__ == '__main__':
    sys.exit(main())
