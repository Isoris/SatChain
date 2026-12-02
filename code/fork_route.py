#!/usr/bin/env python3
"""fork_route.py (SatChain v5.0, 2026-11-25; NEW): THE FORK after step 03.

Routes every stretch of step-03 copies to one of the two paths, in genome coordinates, BEFORE any family exists:
    satDNA         primitive unit >= sat_min bp, tandem (confident copies and span reach the floor of the size rule)
    small_repeat   primitive unit below sat_min: micro and mini; the seeds of the compound / E path
    unrouted       kept with a reason (no confident copy; satellite-size unit below the tandem floor; array without copies)
Units are routed, not whole arrays: a segment = a maximal stretch of consecutive copies of one array whose unit has the same size
class, so a composite array gives several segments. Nothing is dropped: copies in = copies in segments (checked, exit 3 otherwise).

The unit of a copy = the PRIMITIVE period of its class consensus (03_array_consensus.tsv): a 30-bp class that is (AC)15 is a 2-bp
unit. The size limits come from sizerule.py only. The segments are cut so that the class is constant under BOTH rule sets
(legacy_v49 and design); the table gives both and flags every disagreement, so the author can choose the limits on real numbers.

Reads (pristine step-03 tables, before any family is written): <set dir>/03_monomer_copies.tsv, 03_array_consensus.tsv,
02_satellite_arrays.tsv, 03_architecture.tsv (optional: array-level primitive motif and architecture candidate, as annotation).
Writes <dest>/: route_segments.tsv   one row per segment (both sets), the shared-coordinate table both paths read
                route_arrays.tsv     one row per step-02 array: bp per route, composite or not
                satdna_segments.bed, small_repeat_segments.bed (name = segment id | motif)
                small_repeat_seeds.tsv   motif, chrom, start0, end, segment ids: the input of the compound scan (e_compound_scan.py)
                route_summary.tsv    segments, copies and bp per route under each rule set, and the disagreement rows
usage: fork_route.py --genome G --set existing=<dir> [--set new=<dir>] --dest <dir> [--conf 80] [--join-bp 0]"""
import argparse, collections, csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sizerule

csv.field_size_limit(1 << 30)
TAB = '\t'


def prim(seq):
    """primitive unit of a consensus: exact first; with >= 3 periods, up to 20 % period mismatches (an imperfect (AC)n consensus)"""
    u = sizerule.primitive(seq, 0.0)
    if len(u) == len(seq) and len(seq) >= 6:
        s = seq.upper(); n = len(s)
        for p in range(1, min(n // 3, sizerule.PRIM_TOL_MAX_PERIOD) + 1):     # v5.0 (patch review no. 13): tolerant reduction for short motifs only
            bad = sum(1 for i in range(n - p) if s[i] != s[i + p])
            if bad <= sizerule.PRIM_TOL * (n - p):
                cols = [collections.Counter(s[i::p]).most_common(1)[0][0] for i in range(p)]   # majority base per phase
                return sizerule.primitive(''.join(cols), 0.0)   # ACAC (majority of an imperfect (AC)n) -> AC
    return u


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--set', action='append', required=True, help='name=<step-03 folder>')
    ap.add_argument('--dest', required=True); ap.add_argument('--conf', type=float, default=80.0, help='confident copy: complete and identity >= this (as step 56)')
    ap.add_argument('--join-bp', type=int, default=0, help='consecutive copies further apart than this many bp plus one unit start a new segment')
    a = ap.parse_args(); G = a.genome; os.makedirs(a.dest, exist_ok=True)
    act = sizerule.active(); other = [r for r in sizerule.RULES if r != act][0]
    segs, arr_rows, n_in, n_seg_copies = [], [], 0, 0; class_rows = []
    for spec in a.set:
        sname, d = spec.split('=', 1)
        cons = {}
        for r in csv.DictReader(open(os.path.join(d, '03_array_consensus.tsv'), encoding='utf-8'), delimiter=TAB):
            s = r['consensus_sequence']; u = prim(s) if s else ''
            ulen_ = int(float(r['consensus_length_bp'] or 0)) or len(s); per_ = len(u) or len(s) or ulen_ or 1          # ONE period per class, used by the segments and by route_classes.tsv
            cons[(r['array_id'], r['monomer_class'])] = (ulen_, per_, u); uc_ = sizerule.unit_class(per_, act)
            class_rows.append([G, sname, r['array_id'], r['monomer_class'], ulen_, per_, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])
        arch = {}
        pa = os.path.join(d, '03_architecture.tsv')
        if os.path.exists(pa):
            for r in csv.DictReader(open(pa, encoding='utf-8'), delimiter=TAB):
                if r.get('scope', 'array') == 'array': arch[r['array_id']] = (r.get('architecture_candidate', ''), r.get('primitive_motif', ''), r.get('primitive_fraction', ''))
        arrays = collections.OrderedDict()
        for r in csv.DictReader(open(os.path.join(d, '02_satellite_arrays.tsv'), encoding='utf-8'), delimiter=TAB):
            arrays[r['array_id']] = (r['chrom'], int(r['start_0based']), int(r['end']))
        copies = collections.defaultdict(list)
        with open(os.path.join(d, '03_monomer_copies.tsv'), encoding='utf-8') as fh:
            h = fh.readline().rstrip('\n').split(TAB); ix = {k: i for i, k in enumerate(h)}
            need = ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'monomer_class', 'best_alignment_identity', 'complete_or_truncated', 'observed_length_bp']
            miss = [k for k in need if k not in ix]
            if miss: sys.exit(f'!! {d}/03_monomer_copies.tsv lacks columns {miss}')
            iA, iC, iS, iE, iK, iI, iT, iL = (ix[k] for k in need)
            for line in fh:
                f = line.rstrip('\n').split(TAB, max(iA, iC, iS, iE, iK, iI, iT, iL) + 1)
                try: idt = float(f[iI])
                except ValueError: idt = 0.0
                if idt != idt: idt = 0.0                # 2026-12-03: an interruption tile (class I00, configuration L) has no identity (nan)
                copies[f[iA]].append((int(f[iS]), int(f[iE]), f[iK], idt, f[iT] == 'complete', f[iC], int(f[iL] or 0)))
                n_in += 1
        for aid in list(arrays) + [x for x in copies if x not in arrays]:
            ch, a0, a1 = arrays.get(aid, ('', 0, 0)); cl = sorted(copies.get(aid, ()))
            ac = arch.get(aid, ('', '', ''))
            if not cl:
                segs.append(dict(array_id=aid, set=sname, chrom=ch, start0=a0, end=a1, n_copies=0, n_conf=0, idt=0.0, cls='', ncls=0, unit=0, per=0, motif='',
                                 key=None, arch=ac, empty=True)); continue
            cur = None
            for s, e, k, idt, comp, chrom, ol in cl:
                if (aid, k) not in cons:      # a class with copies but no consensus row: its period = the length of its first copy, for ALL its copies; it gets a row in route_classes.tsv
                    cons[(aid, k)] = (ol, ol or 1, ''); uc_ = sizerule.unit_class(ol or 1, act); class_rows.append([G, sname, aid, k, ol, ol or 1, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])
                ulen, per, u = cons[(aid, k)]
                key = (sizerule.unit_class(per, 'legacy_v49'), sizerule.unit_class(per, 'design'))
                if cur is None or key != cur['key'] or s - cur['end'] > a.join_bp + max(per, 1):
                    cur = dict(array_id=aid, set=sname, chrom=chrom or ch, start0=s, end=e, n_copies=0, n_conf=0, idsum=0.0, cc=collections.Counter(), key=key, arch=ac, empty=False, meta={})
                    segs.append(cur)
                cur['end'] = max(cur['end'], e); cur['n_copies'] += 1; cur['idsum'] += idt; cur['cc'][k] += 1; cur['meta'][k] = (ulen, per, u)
                if comp and idt >= a.conf: cur['n_conf'] += 1
                n_seg_copies += 1
    if n_in != n_seg_copies: sys.exit(f'!! fork: {n_in} copies read, {n_seg_copies} in segments: copies were lost (stop)')
    cols = ['genome', 'segment_id', 'array_id', 'set', 'chrom', 'start0', 'end', 'span_bp', 'n_copies', 'n_confident_copies', 'mean_identity', 'dominant_class',
            'n_classes', 'unit_bp', 'primitive_period_bp', 'primitive_motif', 'size_rule', 'unit_class', 'route', 'reason', 'unit_class_legacy_v49', 'unit_class_design',
            'route_legacy_v49', 'route_design', 'rules_disagree', 'array_architecture_candidate', 'array_primitive_motif', 'array_primitive_fraction']
    rows = []
    def decide(per, ncf, span, rule):
        uc = sizerule.unit_class(per, rule)
        if ncf == 0: return uc, 'unrouted', 'no confident copy'
        if uc == 'satellite':
            ok, why = sizerule.tandem_floor(ncf, span, rule)
            return (uc, 'satDNA', '') if ok else (uc, 'unrouted', 'satellite-size unit below the tandem floor: ' + why)
        return uc, 'small_repeat', ''
    for i, sg in enumerate(segs, 1):
        sid = f'{G}_SEG{i:06d}'
        if sg['empty']:
            rows.append([G, sid, sg['array_id'], sg['set'], sg['chrom'], sg['start0'], sg['end'], sg['end'] - sg['start0'], 0, 0, '', '', 0, '', '', '', act, '', 'unrouted',
                         'array without copies in step 03', '', '', 'unrouted', 'unrouted', 'no', *sg['arch']]); continue
        dom = next((k for k, _ in sg['cc'].most_common() if sg['meta'][k][2] != 'N'), sg['cc'].most_common(1)[0][0]); ulen, per, u = sg['meta'][dom]; span = sg['end'] - sg['start0']
        res = {r: decide(per, sg['n_conf'], span, r) for r in sizerule.RULES}
        motif = sizerule.canonical(u) if u and u != 'N' and per < sizerule.limits('design')['sat_min'] else ''
        rows.append([G, sid, sg['array_id'], sg['set'], sg['chrom'], sg['start0'], sg['end'], span, sg['n_copies'], sg['n_conf'], f'{sg["idsum"] / sg["n_copies"]:.2f}', dom,
                     len(sg['cc']), ulen, per, motif, act, res[act][0], res[act][1], res[act][2], res['legacy_v49'][0], res['design'][0], res['legacy_v49'][1], res['design'][1],
                     'yes' if res['legacy_v49'][:2] != res['design'][:2] else 'no', *sg['arch']])
    W = lambda name, header, data: (lambda fh: (fh.write(TAB.join(header) + '\n') if header else None, [fh.write(TAB.join(map(str, r)) + '\n') for r in data], fh.close()))(open(os.path.join(a.dest, name), 'w', encoding='utf-8', newline='\n'))
    W('route_segments.tsv', cols, rows)
    W('route_classes.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'unit_bp', 'primitive_period_bp', 'unit_class', 'lane', 'size_rule'], class_rows)
    c = {k: i for i, k in enumerate(cols)}
    W('satdna_segments.bed', None, [[r[c['chrom']], r[c['start0']], r[c['end']], f'{r[c["segment_id"]]}|{r[c["array_id"]]}|{r[c["unit_bp"]]}'] for r in rows if r[c['route']] == 'satDNA'])
    W('small_repeat_segments.bed', None, [[r[c['chrom']], r[c['start0']], r[c['end']], f'{r[c["segment_id"]]}|{r[c["primitive_motif"]]}'] for r in rows if r[c['route']] == 'small_repeat'])
    W('small_repeat_seeds.tsv', ['genome', 'motif', 'period_bp', 'unit_class', 'chrom', 'start0', 'end', 'segment_id', 'array_id', 'n_confident_copies'],
      [[G, r[c['primitive_motif']], r[c['primitive_period_bp']], r[c['unit_class']], r[c['chrom']], r[c['start0']], r[c['end']], r[c['segment_id']], r[c['array_id']], r[c['n_confident_copies']]]
       for r in rows if r[c['route']] == 'small_repeat' and r[c['primitive_motif']]])
    per_arr = collections.OrderedDict()
    for r in rows:
        d = per_arr.setdefault(r[c['array_id']], dict(set=r[c['set']], chrom=r[c['chrom']], lo=r[c['start0']], hi=r[c['end']], bp=collections.Counter(), n=0))
        d['lo'] = min(d['lo'], r[c['start0']]); d['hi'] = max(d['hi'], r[c['end']]); d['bp'][r[c['route']]] += r[c['span_bp']] if r[c['n_copies']] else 0; d['n'] += 1
    W('route_arrays.tsv', ['genome', 'array_id', 'set', 'chrom', 'start0', 'end', 'n_segments', 'satDNA_bp', 'small_repeat_bp', 'unrouted_bp', 'composition'],
      [[G, k, d['set'], d['chrom'], d['lo'], d['hi'], d['n'], d['bp']['satDNA'], d['bp']['small_repeat'], d['bp']['unrouted'],
        'composite' if d['bp']['satDNA'] and d['bp']['small_repeat'] else 'satDNA only' if d['bp']['satDNA'] else 'small repeats only' if d['bp']['small_repeat'] else 'unrouted only']
       for k, d in per_arr.items()])
    summ = []
    for rule, rc in (('legacy_v49', 'route_legacy_v49'), ('design', 'route_design')):
        agg = collections.defaultdict(lambda: [0, 0, 0, 0])
        for r in rows:
            k = (r[c[rc]], r[c['unit_class_' + rule]]); x = agg[k]; x[0] += 1; x[1] += r[c['n_copies']]; x[2] += r[c['n_confident_copies']]; x[3] += r[c['span_bp']] if r[c['n_copies']] else 0
        for (rt, uc), x in sorted(agg.items()): summ.append([G, rule, 'active' if rule == act else 'other', rt, uc, *x])
    dis = [r for r in rows if r[c['rules_disagree']] == 'yes']
    summ.append([G, 'legacy_v49 vs design', 'disagreement', 'segments that change class or route', '', len(dis), sum(r[c['n_copies']] for r in dis), sum(r[c['n_confident_copies']] for r in dis), sum(r[c['span_bp']] for r in dis)])
    W('route_summary.tsv', ['genome', 'size_rule', 'role', 'route', 'unit_class', 'segments', 'copies', 'confident_copies', 'span_bp'], summ)
    print(f'{G}: {n_in} copies -> {len(rows)} segments ({sum(1 for r in rows if r[c["route"]] == "satDNA")} satDNA, {sum(1 for r in rows if r[c["route"]] == "small_repeat")} small repeat, '
          f'{sum(1 for r in rows if r[c["route"]] == "unrouted")} unrouted); rule {act}; {len(dis)} segments differ under {other}; {a.dest}/route_segments.tsv')


if __name__ == '__main__':
    main()
