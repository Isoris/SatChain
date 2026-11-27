#!/usr/bin/env python3
"""e_seed_tracts.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 4): the input of the E way = (1) the exact
(motif)n TRACTS of the genome sequence inside every step-02 interval, and (2) the SEEDS = the regions the compound scan must read.
A TRACT is a measured feature (bp of motif). A SEED is only a region to read: it can be a whole class segment and must never be
counted as bp of a motif (review finding 2). The rejoin takes the layer motif_tract from e_tracts.tsv, never from e_seeds.tsv.

The E way reads everything: every step-02 interval of every set and every step-03 class, whatever the unit length (size bin = a
column). A seed takes nothing away from the monomer way.

TRACT (direct scan, numpy): a maximal run with s[i] == s[i+p], p = 1..micro motif max of the active size rule (sizerule.micro_motif_max),
length >= max(--min-tract-bp, --min-periods x p) = max(12 bp, 4 periods): the tract definition of the compound scan (MINTRACT), so no
tract the scan can use lies outside a seed. The motif of a run = its first p bases, kept when it is not a repeat of a shorter unit
(layers_common.strict_primitive: whole repeats only, so a period-5 run that starts A-C-A-C-A is kept); canonical motif = the first
rotation over both strands. Windows = the step-02 intervals padded by --pad bp, merged per chromosome; a tract cut by a window border
is flagged (at_window_edge).

Seed sources (column seed_source; a merged seed keeps all of them as a ';' list):
  motif_tract_segment  class segments labelled motif_tract by fork_evidence.py, any unit length. Seed motif = primitive_motif when it is
                       <= micro motif max, else the short motif of the consensus (consensus_motif_1to6 / 1to9); when the class names
                       none the motif is 'unknown' or the long unit: the scan lists such a seed as not scanned, with the reason.
                       Without the evidence tables (said on screen and in e_seeds_sources.tsv): segments of route_segments.tsv with a
                       primitive period <= micro motif max, evidence_label = not_computed.
  short_period_class   segments of a class whose consensus is (motif)n with a period <= micro motif max (fork_route.prim) but whose
                       label is NOT motif_tract (review finding 11: such a class had no class-level seed and no row).
  block_03c            primitive-motif block rows (scope = block) of 03_architecture.tsv of every set.
  tract_in_array       the tracts of the direct scan; exact tracts of one motif (either strand) closer than max(4, period + 1) bp (the
                       scan's point-change limit) are one seed row (n_exact_tracts, exact_tract_bp).
  compound_unit        segments of classes labelled compound_module, and of every class whose consensus, read as a circle, holds a tract
                       part by the tract definition and is not itself (motif)n. Seed motif = the motif of the tract part.
Overlapping seed rows of one canonical motif on one chromosome are merged (merge_seeds). seed_id is built from motif and coordinates
(<G>_S_<chrom>_<start0>_<end>_<motif>), so an id from an older seed table can never name another seed (review finding 15).

Writes <dest>/e_tracts.tsv         every exact tract (the layer motif_tract of the rejoin), with the seed that holds it
       <dest>/e_seeds.tsv          merged seeds (the input of e_compound_scan.py: motif, chrom, start0, end)
       <dest>/e_seed_inputs.tsv    every seed row before merging, with the seed it went into
       <dest>/e_seed_classes.tsv   EVERY step-03 class: seeded (sources, motifs) or not seeded with the reason
       <dest>/e_seeds_summary.tsv  rows and bp per source; exact tract bp inside the seeds; what is new against the old seed file
       <dest>/e_seeds_sources.tsv  every source with its state (present / fallback / absent)
usage: e_seed_tracts.py --genome G [--set name=<step-03 folder> ...] [--fork <dir>] [--dest <dir>] [--fasta FA] [--pad 500] [--chrom C ...] [--region chrom:start-end ...]
       (no --set: <run>/s03_pristine/<G>/existing and new; no --fork / --dest: <run>/fork/<G>)"""
import argparse, collections, hashlib, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule, fork_route
import layers_common as LC
import checkpoint as CK          # v5.0 checkpoint (2026-11-27): unit = chromosome of the direct scan; --fresh = start again
TAB = '\t'; UNKNOWN = 'unknown'
SOURCES = ('motif_tract_segment', 'short_period_class', 'block_03c', 'tract_in_array', 'compound_unit')


def tract_min(p, min_bp=12, min_per=4): return max(min_bp, min_per * p)


def exact_tracts(s, pmax, min_bp=12, min_per=4):
    """exact (motif)n tracts of a sequence: [(start, end, canonical motif, strand)], period 1..pmax, motifs that are no repeat of a shorter unit"""
    if len(s) < 2: return []
    arr = np.frombuffer(s.encode('ascii', 'replace'), dtype=np.uint8); valid = (arr == 65) | (arr == 67) | (arr == 71) | (arr == 84); out = []
    for p in range(1, pmax + 1):
        if len(arr) <= p: break
        eq = (arr[:-p] == arr[p:]) & valid[:-p]
        d = np.diff(np.concatenate(([0], eq.astype(np.int8), [0]))); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
        keep = (en - st + p) >= tract_min(p, min_bp, min_per)
        for i, j in zip(st[keep].tolist(), en[keep].tolist()):
            m = s[i:i + p]
            if len(LC.strict_primitive(m)) != p: continue          # (ACAC)n is found at period 2; a period-5 run starting ACACA is kept
            cm = sizerule.canonical(m); out.append((i, j + p, cm, '+' if m in {cm[k:] + cm[:k] for k in range(p)} else '-'))
    return out


def join_near(tr):
    """exact tracts of one motif closer than the point-change limit -> one row: [start, end, motif, strand, n_exact, exact_bp, longest]"""
    by = collections.defaultdict(list)
    for s, e, m, sd in tr: by[m].append((s, e, sd))
    out = []
    for m, v in by.items():
        lim = max(4, len(m) + 1); cur = None
        for s, e, sd in sorted(v):
            if cur and s - cur[1] <= lim:
                cur[5] += max(0, e - max(s, cur[1])); cur[1] = max(cur[1], e); cur[4] += 1; cur[6] = max(cur[6], e - s)
                if sd != cur[3]: cur[3] = 'mixed'
            else:
                cur = [s, e, m, sd, 1, e - s, e - s]; out.append(cur)
    return out


def circular_tract_motifs(cons, pmax, min_bp=12, min_per=4):
    """canonical motifs that form a tract PART in a class consensus read as a circle (tract shorter than the unit) -> {motif: longest tract}"""
    n = len(cons); found = {}
    for s, e, m, sd in exact_tracts(cons + cons, pmax, min_bp, min_per):
        L = e - s
        if L >= n or s >= n: continue                           # the whole unit is periodic (not a tract PART), or the second copy
        found[m] = max(found.get(m, 0), L)
    return found


def seed_id(G, chrom, s, e, motif): return f'{G}_S_{chrom}_{s}_{e}_{motif}'


def merge_seeds(G, INP):
    """overlapping input rows (>= 1 bp) of one motif on one chromosome -> merged seeds [dict(chrom, motif, start0, end, rows)], sorted;
    every input row gets seed_id"""
    INP.sort(key=lambda r: (r['chrom'], r['motif'], r['start0'], r['end'], r['seed_source'], str(r['source_row'])))
    groups = []; cur = None
    for r in INP:
        if cur and cur['chrom'] == r['chrom'] and cur['motif'] == r['motif'] and r['start0'] < cur['end']: cur['end'] = max(cur['end'], r['end']); cur['rows'].append(r)
        else: cur = dict(chrom=r['chrom'], motif=r['motif'], start0=r['start0'], end=r['end'], rows=[r]); groups.append(cur)
    groups.sort(key=lambda g: (g['chrom'], g['start0'], g['end'], g['motif']))
    for g in groups:
        g['seed_id'] = seed_id(G, g['chrom'], g['start0'], g['end'], g['motif'])
        for r in g['rows']: r['seed_id'] = g['seed_id']
    return groups


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--set', action='append', default=[], help='name=<step-03 folder>')
    ap.add_argument('--fork', default=''); ap.add_argument('--dest', default=''); ap.add_argument('--fasta', default='')
    ap.add_argument('--pad', type=int, default=500, help='bp scanned on each side of a step-02 interval (= PAD of the compound scan)')
    ap.add_argument('--min-tract-bp', type=int, default=12, help='with --min-periods: the tract definition of the compound scan, max(12, 4 x period)')
    ap.add_argument('--min-periods', type=int, default=4)
    ap.add_argument('--scan-merge-bp', type=int, default=2000, help='MERGE of the compound scan (only used to say what the OLD seed file made the scan read)')
    ap.add_argument('--old-seeds', default='', help='old seed file for the comparison (default <fork>/small_repeat_seeds.tsv)')
    CK.add_args(ap); LC.add_scope_args(ap); a = ap.parse_args(); G = a.genome; t0 = time.time(); MB, MP = a.min_tract_bp, a.min_periods
    run = None
    def runroot():
        nonlocal run
        if run is None: run = sc5.run_root()
        return run
    fork = a.fork or f'{runroot()}/fork/{G}'; dest = a.dest or fork; os.makedirs(dest, exist_ok=True); SRC = LC.Sources()
    if a.set: sets = [x.split('=', 1) for x in a.set]
    else:
        sets = []
        for n in ('existing', 'new'):
            d = f'{runroot()}/s03_pristine/{G}/{n}'
            if os.path.isdir(d): sets.append((n, d))
            else: SRC.add(G, f'step-03 set folder ({n})', d, state='absent', note='no --set given and the folder does not exist: this set is NOT read')
        sets = sets or sc5.set_dirs(G)
    scope = LC.Scope(a.chrom, a.region); act = sizerule.active(); PMAX = sizerule.micro_motif_max(act)
    fa = LC.Fai(a.fasta or sc5.fasta(G))
    print(f'{G}: tracts and seeds of the E way; size rule {act}: motif length 1..{PMAX} bp; tract >= max({MB} bp, {MP} periods); pad {a.pad} bp; scope: {scope.text()}', flush=True)

    # ---- tables
    state, ECL, ESEG = LC.load_evidence(fork, G, SRC)
    segidx = LC.Index()
    for r in ESEG: segidx.add(r['chrom'], r['start0'], r['end'], r)
    segidx.finish()
    seg_by_class = collections.defaultdict(list)
    for r in ESEG: seg_by_class[(r['set'], r['array_id'], r['monomer_class'])].append(r)
    large = {(r['set'], r['array_id']) for r in ESEG if r.get('size_bin_' + act) == 'satellite'}      # report column only
    arrays = []; cons = {}; blocks = []
    for sname, d in sets:
        p2 = os.path.join(d, '02_satellite_arrays.tsv')
        if not os.path.exists(p2): sys.exit(f'!! {p2} missing: the tract scan needs the step-02 intervals of set {sname}')
        n0 = len(arrays)
        for r in LC.rd(p2): arrays.append((sname, r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])))
        SRC.add(G, f'02_satellite_arrays ({sname})', p2, rows_in_file=len(arrays) - n0)
        pc = os.path.join(d, '03_array_consensus.tsv'); n0 = len(cons)
        for r in LC.rd(pc): cons[(sname, r['array_id'], r['monomer_class'])] = r['consensus_sequence'].upper()
        SRC.add(G, f'03_array_consensus ({sname})', pc, rows_in_file=len(cons) - n0)
        pa = os.path.join(d, '03_architecture.tsv'); n0 = len(blocks)
        for i, r in enumerate(LC.rd(pa), 1):
            if r.get('scope') == 'block': blocks.append((sname, r, i))
        SRC.add(G, f'03_architecture ({sname})', pa, rows_in_file=len(blocks) - n0, note='rows of scope = block' if os.path.exists(pa) else 'source block_03c has no rows for this set')
    aidx = LC.Index()
    for sname, aid, ch, s, e in arrays: aidx.add(ch, s, e, (sname, aid))
    aidx.finish()

    INP = []; CLS = collections.defaultdict(lambda: dict(src=set(), mot=set(), why=''))
    def add(source, motif, chrom, s, e, sets_, aids, classes, label, row_id, ckey=None, **kw):
        if e <= s or not motif: return
        if ckey is not None and not scope.has(chrom, s, e): CLS[ckey]['why'] = CLS[ckey]['why'] or 'outside the test restriction of this call'; return
        if not scope.has(chrom, s, e): return
        if ckey is not None: CLS[ckey]['src'].add(source); CLS[ckey]['mot'].add(motif)
        INP.append(dict(genome=G, set=sets_, array_id=aids, monomer_class=classes, chrom=chrom, start0=s, end=e, motif=motif, period_bp=len(motif) if motif != UNKNOWN else '', seed_source=source,
                        evidence_label=label, source_row=row_id, **kw))
    okseq = lambda q: bool(q) and not set(q) - set('ACGT')

    # ---- 1. motif_tract_segment
    for r in ESEG:
        k = (r['set'], r['array_id'], r['monomer_class']); ev = ECL.get(k) or {}
        m = (r.get('primitive_motif') or ev.get('primitive_motif') or '').upper(); note = ''
        if state == 'evidence':
            if r['evidence_label'] != 'motif_tract': continue
            if not m:
                c0 = cons.get(k, ''); m = fork_route.prim(c0) if okseq(c0) else ''
            if okseq(m) and len(LC.strict_primitive(m)) > PMAX:
                cm = (ev.get(f'consensus_motif_1to{PMAX}') or '').upper()
                if okseq(cm) and len(LC.strict_primitive(cm)) <= PMAX: note = f'motif of the consensus (consensus_motif_1to{PMAX}); primitive_motif of the class is {len(m)} bp'; m = cm
                else: note = f'primitive_motif of the class is {len(m)} bp and the evidence table names no motif <= {PMAX} bp (label by test R3)'
        else:
            try: ok = bool(m) and 0 < int(float(r['primitive_period_bp'])) <= PMAX
            except ValueError: ok = False
            if not ok: continue
        if not okseq(m): m = UNKNOWN; note = 'no primitive motif given, or letters other than A C G T'
        else: m = sizerule.canonical(LC.strict_primitive(m))
        add('motif_tract_segment', m, r['chrom'], r['start0'], r['end'], r['set'], r['array_id'], r['monomer_class'], r['evidence_label'], r.get('segment_id', ''), ckey=k, note=note, context_unit_bp=r.get('unit_bp', ''))
    # ---- 2. block_03c
    for sname, r, i in blocks:
        m = (r.get('primitive_motif') or '').upper()
        if not m: continue
        add('block_03c', sizerule.canonical(LC.strict_primitive(m)) if okseq(m) else UNKNOWN, r['chrom'], int(r['start_0based']), int(r['end']), sname, r['array_id'], '', '', f'03_architecture.tsv:{sname}:{i}',
            note='' if okseq(m) else f'03c motif {m}: letters other than A C G T (a run of N is not a tract)')
    # ---- 3. the direct scan: union of the padded intervals per chromosome, each window scanned once
    win = collections.defaultdict(list)
    for sname, aid, ch, s, e in arrays:
        if ch not in fa.idx: sys.exit(f'!! array {aid}: chromosome {ch} is not in {fa.path}.fai')
        if scope.has(ch, s - a.pad, e + a.pad): win[ch].append((max(0, s - a.pad), min(fa.length(ch), e + a.pad)))
    TR = []; nwin = nbp = 0
    def where(ch, x, y):
        hit = aidx.q(ch, x, y)
        sg = max(segidx.q(ch, x, y), key=lambda z: (min(y, z[1]) - max(x, z[0]), -z[0]), default=None)
        ctx = 'pad_outside_array' if not hit else 'inside_array_outside_class_segments' if sg is None else f"inside_class_segment_{sg[2].get('size_bin_' + act) or 'unknown'}_unit"
        hs = sorted({h[2] for h in hit}) or sorted({h[2] for h in aidx.q(ch, x - a.pad, y + a.pad)})
        return hs, sg[2] if sg else None, ctx, 'yes' if any(h in large for h in hs) else 'no'
    # v5.0 checkpoint (2026-11-27): UNIT = chromosome of the direct scan (the numpy tract scan of every window); the tracts of a chromosome
    # are saved when it is done (<dest>/_checkpoint/e_seed_scan.jsonl) and taken back on a restart. Deterministic: same bytes.
    CPS = CK.Checkpoint(dest, 'e_seed_scan', dict(step='e_seed_tracts direct scan', genome=G, pmax=PMAX, min_bp=MB, min_per=MP, pad=a.pad, scope=scope.text(), fasta=CK.stat_of(fa.path),
                                                  windows=hashlib.md5(repr(sorted((c, sorted(v)) for c, v in win.items())).encode()).hexdigest(),
                                                  code={f: CK.md5_of(os.path.join(os.path.dirname(os.path.abspath(__file__)), f)) for f in ('e_seed_tracts.py', 'layers_common.py', 'checkpoint.py')}),
                        fresh=True if a.fresh else None, quiet=False)
    for ch in sorted(win):
        merged = []
        for s, e in sorted(win[ch]):
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        if CPS.done(ch): scanned = [(s, e, n, [tuple(t) for t in ex]) for s, e, n, ex in CPS.get(ch)]
        else:
            scanned = []
            for s, e in merged:
                seq = fa.get(ch, s, e); scanned.append((s, e, len(seq), exact_tracts(seq, PMAX, MB, MP)))
            CPS.save(ch, scanned)
        for s, e, nseq, ex in scanned:
            nwin += 1; nbp += e - s
            for t0_, t1_, m, sd in ex:
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                TR.append(dict(genome=G, set=';'.join(sorted({h[0] for h in hs})), array_id=';'.join(h[1] for h in hs), monomer_class=sg['monomer_class'] if sg else '', chrom=ch, start0=x, end=y,
                               tract_id=f'{G}_T_{ch}_{x}_{y}_{m}', motif=m, period_bp=len(m), bp=y - x, strand=sd, context=ctx, context_unit_bp=sg.get('unit_bp', '') if sg else '',
                               context_evidence_label=sg['evidence_label'] if sg else '', array_has_satellite_size_unit=big,
                               at_window_edge='yes' if (t0_ == 0 and s > 0) or (t1_ == nseq and e < fa.length(ch)) else 'no'))
            for t0_, t1_, m, sd, nex, exbp, longest in join_near(ex):
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                add('tract_in_array', m, ch, x, y, ';'.join(sorted({h[0] for h in hs})), ';'.join(h[1] for h in hs), sg['monomer_class'] if sg else '', sg['evidence_label'] if sg else '',
                    f'{ch}:{x}-{y}', strand=sd, n_exact_tracts=nex, exact_tract_bp=exbp, tract_bp_max=longest, context=ctx, array_has_satellite_size_unit=big, context_unit_bp=sg.get('unit_bp', '') if sg else '')
    print(f'{G}: direct scan: {nwin} windows, {nbp / 1e6:.2f} Mb, {len(TR)} exact (motif)n tracts, {sum(r["bp"] for r in TR)} bp ({sum(1 for r in TR if r["at_window_edge"] == "yes")} cut by a window border)', flush=True)
    # ---- 4 + 5. class-level seeds: short_period_class, compound_unit; and the row of every class
    for k in sorted(set(cons) | set(ECL)):
        sname, aid, cl = k; c = cons.get(k); ev = ECL.get(k) or {}; lab = ev.get('evidence_label', '')
        if c is None: CLS[k]['why'] = CLS[k]['why'] or 'no consensus row in 03_array_consensus.tsv (class known from the evidence table only)'; continue
        if not c or set(c) - set('ACGTN'): CLS[k]['why'] = CLS[k]['why'] or 'consensus empty or with letters other than A C G T N'; continue
        segs = seg_by_class.get(k, [])
        if not segs: CLS[k]['why'] = CLS[k]['why'] or 'no segment of this class in the segment table'; continue
        pu = fork_route.prim(c) if 'N' not in c else c; mots = {}
        if len(pu) <= PMAX:
            if state == 'evidence' and lab != 'motif_tract':       # finding 11: (motif)n consensus, another label
                m = sizerule.canonical(LC.strict_primitive(pu))
                for sg in segs: add('short_period_class', m, sg['chrom'], sg['start0'], sg['end'], sname, aid, cl, sg['evidence_label'], sg.get('segment_id', ''), ckey=k,
                                    note=f'consensus is ({pu})n; class label {lab or "none"}', context_unit_bp=len(c))
            if lab != 'compound_module': continue
        if lab == 'compound_module':
            pm = (ev.get('primitive_motif') or '').upper()
            if okseq(pm) and len(LC.strict_primitive(pm)) <= PMAX: mots[sizerule.canonical(LC.strict_primitive(pm))] = 'evidence primitive_motif'
        for m, L in circular_tract_motifs(c, PMAX, MB, MP).items(): mots.setdefault(m, f'consensus tract part {L} bp of {len(c)} bp')
        if not mots:
            CLS[k]['why'] = CLS[k]['why'] or 'consensus is not (motif)n and holds no (motif)n tract part: no class-level seed (exact tracts in its arrays are seeds through tract_in_array)'; continue
        for sg in segs:
            for m, why in sorted(mots.items()):
                add('compound_unit', m, sg['chrom'], sg['start0'], sg['end'], sname, aid, cl, sg['evidence_label'], sg.get('segment_id', ''), ckey=k,
                    note=why + ('; class label compound_module' if lab == 'compound_module' else ''), context_unit_bp=len(c))
    if state == 'fallback': print(f'{G}: FALLBACK mode: no class is labelled ({LC.NOT_COMPUTED}); the segments of a class = the route segments whose dominant class it is', flush=True)
    CR = []
    for k in sorted(set(cons) | set(ECL)):
        d = CLS[k]; c = cons.get(k) or ''; ev = ECL.get(k) or {}
        CR.append(dict(genome=G, set=k[0], array_id=k[1], monomer_class=k[2], unit_bp=len(c) or ev.get('unit_bp', ''), primitive_period_bp=len(fork_route.prim(c)) if okseq(c) else ev.get('primitive_period_bp', ''),
                       evidence_label=ev.get('evidence_label', ''), n_segments=len(seg_by_class.get(k, [])), seeded='yes' if d['src'] else 'no', seed_sources=';'.join(sorted(d['src'])), seed_motifs=';'.join(sorted(d['mot'])),
                       reason_not_seeded='' if d['src'] else d['why'] or 'no rule applied'))

    # ---- comparison with the old seed file
    oldp = a.old_seeds or os.path.join(fork, 'small_repeat_seeds.tsv'); old = collections.defaultdict(LC.Index); oldreg = collections.defaultdict(LC.Index); have_old = os.path.exists(oldp)
    OLD_MMAX = int(sc5.switch('e_motif_max_bp', PMAX) or PMAX)
    if have_old:
        byk = collections.defaultdict(list); n = 0
        for r in LC.rd(oldp):
            m = sizerule.canonical(sizerule.primitive(r['motif'].upper())); old[m].add(r['chrom'], int(r['start0']), int(r['end'])); n += 1
            if len(m) <= OLD_MMAX: byk[(m, r['chrom'])].append((int(r['start0']), int(r['end'])))
        for (m, ch), v in byk.items():
            cur = None
            for s, e in sorted(v):
                if cur and s - cur[1] <= a.scan_merge_bp: cur[1] = max(cur[1], e)
                else:
                    if cur: oldreg[m].add(ch, max(0, cur[0] - a.pad), cur[1] + a.pad)
                    cur = [s, e]
            if cur: oldreg[m].add(ch, max(0, cur[0] - a.pad), cur[1] + a.pad)
        SRC.add(G, 'small_repeat_seeds (old seed file, comparison only)', oldp, rows_in_file=n, note=f'old scan regions = seeds of motifs <= {OLD_MMAX} bp merged within {a.scan_merge_bp} bp, padded {a.pad} bp')
    else: SRC.add(G, 'small_repeat_seeds (old seed file, comparison only)', oldp, state='absent', note='columns old_seed_same_motif and in_old_scan_region = not_compared')
    def vs_old(m, ch, s, e):
        if not have_old: return 'not_compared', 'not_compared'
        return ('yes' if m in old and old[m].q(ch, s, e) else 'no'), ('yes' if m in oldreg and any(x[0] <= s and x[1] >= e for x in oldreg[m].q(ch, s, e)) else 'no')
    for r in INP: r['old_seed_same_motif'], r['in_old_scan_region'] = vs_old(r['motif'], r['chrom'], r['start0'], r['end'])

    # ---- merge, tables
    groups = merge_seeds(G, INP); sidx = collections.defaultdict(LC.Index)
    lst = lambda v, cap=12: ';'.join(v[:cap]) + (f';...(+{len(v) - cap})' if len(v) > cap else '')
    SEEDS = []
    for g in groups:
        rows = g['rows']; sidx[g['motif']].add(g['chrom'], g['start0'], g['end'], g['seed_id'])
        uniq = lambda k: sorted({x for r in rows for x in str(r.get(k) or '').split(';') if x})
        so, sr = vs_old(g['motif'], g['chrom'], g['start0'], g['end']); cnt = collections.Counter(r['seed_source'] for r in rows)
        SEEDS.append(dict(genome=G, set=';'.join(uniq('set')), array_id=lst(uniq('array_id')), monomer_class=lst(uniq('monomer_class')), chrom=g['chrom'], start0=g['start0'], end=g['end'], seed_id=g['seed_id'],
                          motif=g['motif'], period_bp=len(g['motif']) if g['motif'] != UNKNOWN else '', span_bp=g['end'] - g['start0'], seed_source=';'.join(sorted(cnt)), n_inputs=len(rows),
                          n_inputs_by_source=';'.join(f'{k}:{v}' for k, v in sorted(cnt.items())), evidence_label=';'.join(uniq('evidence_label')),
                          exact_tract_bp=sum(r['exact_tract_bp'] for r in rows if r['seed_source'] == 'tract_in_array'),
                          tract_bp_max=max((r['tract_bp_max'] for r in rows if r['seed_source'] == 'tract_in_array'), default=''),
                          array_has_satellite_size_unit=';'.join(uniq('array_has_satellite_size_unit')), old_seed_same_motif=so, in_old_scan_region=sr))
    for x in sidx.values(): x.finish()
    for r in TR:
        h = [z for z in sidx[r['motif']].q(r['chrom'], r['start0'], r['end']) if z[0] <= r['start0'] and z[1] >= r['end']] if r['motif'] in sidx else []
        r['seed_id'] = h[0][2] if h else ''
    head = [f'({G}; e_seed_tracts.py) size rule {act}, motif 1..{PMAX} bp, tract >= max({MB} bp, {MP} periods), pad {a.pad} bp; scope: {scope.text()}',
            f'evidence tables: {state}' + ('' if state == 'evidence' else f' (evidence_label = {LC.NOT_COMPUTED}: fork_evidence.py tables absent)')]
    TC = LC.KEY + ['tract_id', 'motif', 'period_bp', 'bp', 'strand', 'context', 'context_unit_bp', 'context_evidence_label', 'array_has_satellite_size_unit', 'at_window_edge', 'seed_id']
    TR.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif']))
    LC.wr(os.path.join(dest, 'e_tracts.tsv'), TC, TR, ['e_tracts.tsv: every EXACT (motif)n tract of the direct scan = the layer motif_tract of the rejoin (bp of motif). A seed is not a tract.'] + head)
    SC = LC.KEY + ['seed_id', 'motif', 'period_bp', 'span_bp', 'seed_source', 'n_inputs', 'n_inputs_by_source', 'evidence_label', 'exact_tract_bp', 'tract_bp_max', 'array_has_satellite_size_unit',
                   'old_seed_same_motif', 'in_old_scan_region']
    LC.wr(os.path.join(dest, 'e_seeds.tsv'), SC, SEEDS, ['e_seeds.tsv: SEEDS = regions the compound scan must read. span_bp is NOT bp of motif (exact_tract_bp is).'] + head)
    IC = LC.KEY + ['seed_id', 'motif', 'period_bp', 'seed_source', 'source_row', 'evidence_label', 'strand', 'n_exact_tracts', 'exact_tract_bp', 'tract_bp_max', 'context', 'context_unit_bp',
                   'array_has_satellite_size_unit', 'old_seed_same_motif', 'in_old_scan_region', 'note']
    INP.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif'], r['seed_source'], str(r['source_row'])))
    LC.wr(os.path.join(dest, 'e_seed_inputs.tsv'), IC, INP, head)
    LC.wr(os.path.join(dest, 'e_seed_classes.tsv'), ['genome', 'set', 'array_id', 'monomer_class', 'unit_bp', 'primitive_period_bp', 'evidence_label', 'n_segments', 'seeded', 'seed_sources', 'seed_motifs', 'reason_not_seeded'], CR, head)

    # ---- summary
    SUM = []
    def srow(table, group, rows, key_bp, exact=None):
        c = collections.Counter(); bp = 0
        for r in rows:
            bp += key_bp(r); c['n'] += 1; c['old'] += r.get('old_seed_same_motif') == 'yes'; c['reg'] += r.get('in_old_scan_region') == 'yes'; c['new'] += r.get('in_old_scan_region') == 'no'
        nc = not have_old or (rows and 'in_old_scan_region' not in rows[0])
        SUM.append(dict(genome=G, table=table, group=group, rows=c['n'], span_bp=bp, exact_tract_bp='' if exact is None else exact, overlap_old_seed_same_motif='not_compared' if nc else c['old'],
                        inside_old_scan_region='not_compared' if nc else c['reg'], outside_old_scan_region_new='not_compared' if nc else c['new']))
    ibp = lambda r: r['end'] - r['start0']
    for s in SOURCES: srow('seed inputs by seed_source', s, [r for r in INP if r['seed_source'] == s], ibp)
    T = [r for r in INP if r['seed_source'] == 'tract_in_array']
    for k in sorted({(r['array_has_satellite_size_unit'], r['context']) for r in T}):
        srow('tract_in_array by array_has_satellite_size_unit | context', ' | '.join(k), [r for r in T if (r['array_has_satellite_size_unit'], r['context']) == k], ibp)
    for k in sorted({r['period_bp'] for r in TR}): srow('exact tracts by period_bp', str(k), [r for r in TR if r['period_bp'] == k], ibp, sum(r['bp'] for r in TR if r['period_bp'] == k))
    srow('exact tracts', 'all', TR, ibp, sum(r['bp'] for r in TR))
    srow('exact tracts >= 20 bp (v4.9 template threshold)', '>= 20 bp', [r for r in TR if r['bp'] >= 20], ibp, sum(r['bp'] for r in TR if r['bp'] >= 20))
    srow('merged seeds', 'all', SEEDS, lambda r: r['span_bp'], sum(r['exact_tract_bp'] for r in SEEDS))
    for k, _ in collections.Counter(r['seed_source'] for r in SEEDS).most_common():
        srow('merged seeds by source combination', k, [r for r in SEEDS if r['seed_source'] == k], lambda r: r['span_bp'], sum(r['exact_tract_bp'] for r in SEEDS if r['seed_source'] == k))
    srow('merged seeds, motif unknown or longer than the micro motif max', f'> {PMAX} bp or unknown', [r for r in SEEDS if r['period_bp'] == '' or r['period_bp'] > PMAX], lambda r: r['span_bp'])
    cc = collections.Counter((r['seeded'], r['reason_not_seeded'].split(':')[0][:80]) for r in CR)
    for (sd, why), n in sorted(cc.items()): SUM.append(dict(genome=G, table='classes (e_seed_classes.tsv)', group=f'seeded {sd}' + (f': {why}' if why else ''), rows=n))
    LC.wr(os.path.join(dest, 'e_seeds_summary.tsv'), ['genome', 'table', 'group', 'rows', 'span_bp', 'exact_tract_bp', 'overlap_old_seed_same_motif', 'inside_old_scan_region', 'outside_old_scan_region_new'], SUM, head)
    SRC.add(G, 'genome FASTA (.fai)', fa.path + '.fai', rows_in_file=len(fa.idx), want_md5=False)
    SRC.write(os.path.join(dest, 'e_seeds_sources.tsv'))
    c = collections.Counter(r['seed_source'] for r in INP)
    print(f'{G}: {len(TR)} exact tracts; {len(INP)} seed rows (' + ', '.join(f'{k} {c[k]}' for k in SOURCES) + f') -> {len(SEEDS)} merged seeds (span {sum(r["span_bp"] for r in SEEDS)} bp, exact tract bp inside '
          f'{sum(r["exact_tract_bp"] for r in SEEDS)}); classes seeded {sum(1 for r in CR if r["seeded"] == "yes")} of {len(CR)}; {time.time() - t0:.0f} s; peak memory {LC.peak_mb()} MB; {dest}/e_seeds.tsv', flush=True)


if __name__ == '__main__':
    main()
