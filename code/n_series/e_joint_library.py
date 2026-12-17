"""e_joint_library.py (stage e_joint_library; 2026-12-17, lane WL139): the JOINT E library of all genomes of a run.
The E library of stage e_library is per genome (Gar_* and Mac_* entries are clustered apart). This stage pools the genomes:
  E elements   every per-genome entry (reference + its copies) is placed in a JOINT ENTRY by the rule of the per-genome entries, taken from
               e_compound_scan.py itself (n_series.common.scan_namespace: gid() = global identity over the longer sequence >= MATCH = 80 %;
               nested = the shorter reference inside the longer one at >= NEST = 90 % of the shorter, length ratio >= 0.5), per host motif,
               in the motif reading (the strand the scan gave the copy). For a motif that is its own reverse complement (AT, CG, AATT...)
               the reading has no defined strand: both strands are compared and the strand of the match is written.
  founder rule genomes are added in the order given; inside a genome the entries go by copies (most first). An entry joins the founder it
               matches best (global before nested, then identity, then the older founder), else it FOUNDS a joint entry. Only founder
               references are compared (no chaining), so ADDING A GENOME NEVER CHANGES THE ROWS OF THE GENOMES ALREADY IN THE LIBRARY
               (the rule of the satellite cross-species library, claim C23). Every other founder an entry also matches is one row of
               E_joint_links.tsv (ambiguity is listed, never resolved silently). The per-genome ids stay the reported ids.
  copies       a copy belongs to the joint entry of its per-genome entry: every copy is assigned exactly once (checked).
               identity_to_joint_reference is measured per copy and written, it does not move a copy.
  open slots   short interruptions that are in NO per-genome entry (singletons of the scan) are compared with the founders of their
               motif (first founder in library order at >= MATCH): a joint entry without an entry in a genome can still have matching
               sequence there. That is detection status CANDIDATE, never PRESENT and never a loss.
  E modules    compound_module rows of E_units.tsv with a sequence become the entity table E_module_entities.tsv (entity_class E_MODULE)
               and go through the EXISTING `xsp_library.py joint` (JOINT_REPEAT_CROSSWALK_v1), called in process with the rule of
               settings [e_module_rule] (PROVISIONAL until n08) for this call only; outputs in <out>/epath/joint_library/xsp_joint.
               Gene arrays and TE are as in cmd_joint (this stage adds no TE table).
  pooled check --pooled-check: ALL short interruptions of all genomes pooled per motif and clustered ONCE with the scan's cluster()
               (the literal per-genome procedure on the pooled set). It is a cross-check of the founder rule (E_joint_pooled_check.tsv),
               not the id-bearing library: a pooled re-clustering has no stable ids when a genome is added.
Outputs (<out>/epath/joint_library): E_joint_entries.tsv, E_joint_crosswalk.tsv, E_joint_counts.tsv (long: joint entry x genome),
E_joint_links.tsv, E_joint_copies.tsv.gz, E_joint_library.fa, E_joint_order_audit.tsv, E_module_entities.tsv, E_joint_pooled_check.tsv,
E_joint_pooled_members.tsv.gz, CHECKS.tsv, MANIFEST.tsv, README_E_JOINT.md. Descriptive: no ancestry, gain or loss is read from these tables.
usage: python -B -P -X utf8 code/n_series/e_joint_library.py --run <run root> [--out <root>] --genomes Gar Mac [--pooled-check] [--no-modules]"""
import argparse, collections, hashlib, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import edlib
from n_series.common import rc, read_tsv, write_tsv, check_row, CHECK_COLUMNS, scan_namespace, is_self_rc, md5, CODE

SUB = 'epath/joint_library'
NEST_MIN_RATIO = 0.5          # the nested rule of e_compound_scan.cluster(): len(shorter) / len(longer) >= 0.5 (a literal there; pinned by tests/test_n_series.py)
XCOLS = ['joint_id', 'genome', 'entry_id', 'library_id', 'host_motif', 'role', 'relation', 'identity_to_joint_reference', 'strand_to_joint_reference', 'reference_sequence',
         'reference_bp', 'copies', 'entry_state', 'other_founders_matched']
ECOLS = ['joint_id', 'joint_uid', 'host_motif', 'reference_sequence', 'reference_bp', 'founder_genome', 'founder_entry', 'strand_rule', 'n_genomes_present', 'sharing_class',
         'n_entries', 'copies_total']
CCOLS = ['joint_id', 'genome', 'detection_status', 'n_entries', 'entry_ids', 'copies', 'copies_above_chance', 'copies_ge_cut_to_joint_reference', 'open_slots_matching', 'slots_of_motif_scanned']
LCOLS = ['genome', 'entry_id', 'joint_id_assigned', 'joint_id_other', 'relation', 'identity', 'strand', 'note']
PCOLS = ['copy_key', 'genome', 'entry_id', 'joint_id', 'host_motif', 'sequence_motif_reading', 'identity_to_entry_reference', 'identity_to_joint_reference', 'ge_cut', 'assignment']


class Rule:
    """the entry rule, bound to the scan: gid / MATCH / NEST come from e_compound_scan.py"""
    def __init__(self, ns=None):
        ns = ns or scan_namespace(); self.ns = ns; self.gid = ns['gid']; self.MATCH = ns['MATCH']; self.NEST = ns['NEST']; self.cluster = ns['cluster']

    def ident(self, a, b):
        """100 x (1 - NW edit distance / longer length): the metric of gid() without its length-ratio gate (for reporting only)"""
        if not a or not b: return 0.0
        return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))

    def match(self, q, ref, both_strands=False):
        """q against a founder reference -> (rank, identity, strand, relation) of the best reading, or None. rank 0 = global (>= MATCH over
        the longer), rank 1 = nested (the shorter inside the longer at >= NEST % of the shorter, length ratio >= 0.5)"""
        best = None
        for strand, s in ((('+', q), ('-', rc(q))) if both_strands else (('+', q),)):
            g = self.gid(s, ref); cand = None
            if g >= self.MATCH: cand = (0, round(g, 2), strand, 'global')
            else:
                sh, lo = (s, ref) if len(s) <= len(ref) else (ref, s)
                if sh and len(sh) < len(lo) and len(sh) / len(lo) >= NEST_MIN_RATIO:
                    idn = 100 * (1 - edlib.align(sh, lo, mode='HW')['editDistance'] / len(sh))
                    if idn >= self.NEST: cand = (1, round(idn, 2), strand, 'nested')
            if cand and (best is None or (cand[0], -cand[1]) < (best[0], -best[1])): best = cand
        return best


def load_entries(compounds_dir, genomes):
    """{G: [entry dict]} from <G>_elements.tsv, and {G: [copy dict]} from <G>_element_copies.tsv, {G: [slot dict]} from <G>_interruptions.tsv"""
    ent, cop, slots = {}, {}, {}
    for G in genomes:
        ent[G] = [dict(entry_id=r['element'], genome=G, motif=r['motif'], reference=r['reference_sequence'].upper(), copies=int(r['copies']), state=r['status']) for r in read_tsv(f'{compounds_dir}/{G}_elements.tsv')]
        cop[G] = [dict(copy_key=f"{r['element']}|{r['chrom']}:{r['start0']}-{r['end']}", genome=G, entry_id=r['element'], motif=r['motif'], seq=r['sequence_motif_reading'].upper(),
                       slot=(r['motif'], r['block'], r['start0'], r['end'])) for r in read_tsv(f'{compounds_dir}/{G}_element_copies.tsv')]
        p = f'{compounds_dir}/{G}_interruptions.tsv'
        slots[G] = [dict(genome=G, motif=r['motif'], seq=r['sequence_motif_reading'].upper(), slot=(r['motif'], r['block'], r['start0'], r['end']), chrom=r['chrom'], start0=r['start0'], end=r['end'])
                    for r in read_tsv(p)] if os.path.exists(p) else []
    return ent, cop, slots


def build_joint(entries, order, rule):
    """the founder rule. entries = {G: [dict(entry_id, genome, motif, reference, copies, state)]}; order = genomes in the order of addition.
    -> (founders {motif: [founder dict]}, crosswalk rows, link rows). Deterministic; depends on nothing but its arguments."""
    founders = collections.defaultdict(list); xw = []; links = []
    for G in order:
        for e in sorted(entries.get(G, []), key=lambda r: (-r['copies'], r['entry_id'])):
            m = e['motif']; both = is_self_rc(m); hits = []
            for f in founders[m]:
                h = rule.match(e['reference'], f['reference'], both)
                if h: hits.append((h[0], -h[1], f['n'], h, f))
            hits.sort(key=lambda x: x[:3])
            if hits:
                _, _, _, h, f = hits[0]; role = 'member'; rel = h[3]; idn = h[1]; strand = h[2]
                for _, _, _, h2, f2 in hits[1:]:
                    links.append(dict(genome=G, entry_id=e['entry_id'], joint_id_assigned=f['joint_id'], joint_id_other=f2['joint_id'], relation=h2[3], identity=h2[1], strand=h2[2],
                                      note='the entry also matches this founder; it stays with the best one (no chaining, no merge of joint entries)'))
            else:
                f = dict(n=len(founders[m]) + 1, motif=m, reference=e['reference'], founder_genome=G, founder_entry=e['entry_id']); f['joint_id'] = f"JE_{m}_{f['n']:04d}"
                founders[m].append(f); role = 'founder'; rel = 'founder'; idn = 100.0; strand = '+'
            e['joint_id'] = f['joint_id']; e['joint_strand'] = strand
            xw.append(dict(joint_id=f['joint_id'], genome=G, entry_id=e['entry_id'], library_id=e.get('library_id', ''), host_motif=m, role=role, relation=rel, identity_to_joint_reference=idn,
                           strand_to_joint_reference=strand, reference_sequence=e['reference'], reference_bp=len(e['reference']), copies=e['copies'], entry_state=e['state'], other_founders_matched=max(0, len(hits) - 1)))
    return founders, xw, links


def assign_copies(copies, entries, founders, order, rule):
    """every copy -> the joint entry of its per-genome entry (exactly once), with its own identity to the joint reference"""
    jof = {(e['genome'], e['entry_id']): (e['joint_id'], e['joint_strand']) for G in order for e in entries.get(G, [])}
    ref = {f['joint_id']: f['reference'] for fl in founders.values() for f in fl}; out = []; cache = {}; own = {(e['genome'], e['entry_id']): e['reference'] for G in order for e in entries.get(G, [])}; oc = {}
    for G in order:
        for c in copies.get(G, []):
            jid, strand = jof.get((G, c['entry_id']), ('', '+'))
            if not jid:
                out.append(dict(copy_key=c['copy_key'], genome=G, entry_id=c['entry_id'], joint_id='', host_motif=c['motif'], sequence_motif_reading=c['seq'], identity_to_joint_reference='', ge_cut='', assignment='UNASSIGNED: its entry is not in <G>_elements.tsv')); continue
            k = (c['seq'], jid, strand); ko = (c['seq'], own[(G, c['entry_id'])])
            if ko not in oc: oc[ko] = round(rule.ident(*ko), 2)
            if k not in cache: cache[k] = round(rule.ident(rc(c['seq']) if strand == '-' else c['seq'], ref[jid]), 2)
            out.append(dict(copy_key=c['copy_key'], genome=G, entry_id=c['entry_id'], joint_id=jid, host_motif=c['motif'], sequence_motif_reading=c['seq'], identity_to_entry_reference=oc[ko], identity_to_joint_reference=cache[k],
                            ge_cut=cache[k] >= rule.MATCH, assignment='through its per-genome entry'))
    return out


def open_slots(slots, copies, founders, order, rule):
    """short interruptions in no per-genome entry -> the FIRST founder of their motif (library order) at >= MATCH (global rule only).
    -> Counter (joint_id, genome), Counter (genome, motif) of all slots, number of open slots, number matched"""
    hit = collections.Counter(); scanned = collections.Counter(); n_open = collections.Counter(); n_hit = collections.Counter()
    for G in order:
        used = {c['slot'] for c in copies.get(G, [])}; cache = {}
        for s in slots.get(G, []):
            scanned[(G, s['motif'])] += 1
            if s['slot'] in used: continue
            n_open[G] += 1; k = (s['motif'], s['seq'])
            if k not in cache:
                both = is_self_rc(s['motif']); cache[k] = ''
                for f in founders.get(s['motif'], []):
                    if rule.gid(s['seq'], f['reference']) >= rule.MATCH or (both and rule.gid(rc(s['seq']), f['reference']) >= rule.MATCH): cache[k] = f['joint_id']; break
            if cache[k]: hit[(cache[k], G)] += 1; n_hit[G] += 1
    return hit, scanned, n_open, n_hit


def tables(founders, xw, pcop, hit, scanned, order):
    """-> (entry rows, count rows). sharing_class names the genomes with an entry (PRESENT) in the joint entry, in the order of addition"""
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in xw: by[r['joint_id']][r['genome']].append(r)
    cge = collections.Counter();
    for c in pcop:
        if c['joint_id'] and c['ge_cut'] is True: cge[(c['joint_id'], c['genome'])] += 1
    E, C = [], []
    for m in sorted(founders):
        for f in founders[m]:
            j = f['joint_id']; present = [G for G in order if by[j].get(G)]
            E.append(dict(joint_id=j, joint_uid=hashlib.sha1(f"{m}|{f['reference']}".encode()).hexdigest()[:12], host_motif=m, reference_sequence=f['reference'], reference_bp=len(f['reference']),
                          founder_genome=f['founder_genome'], founder_entry=f['founder_entry'], strand_rule='both strands (the motif is its own reverse complement)' if is_self_rc(m) else 'motif reading',
                          n_genomes_present=len(present), sharing_class='+'.join(present) if len(present) > 1 else present[0] + '_only', n_entries=sum(len(v) for v in by[j].values()),
                          copies_total=sum(r['copies'] for v in by[j].values() for r in v)))
            for G in order:
                rows = by[j].get(G, []); os_ = hit.get((j, G), 0); sc = scanned.get((G, m), 0)
                st = 'PRESENT' if rows else 'CANDIDATE (open slots match, no entry)' if os_ else 'NOT_DETECTED_IN_SCANNED_SLOTS' if sc else 'NOT_ASSESSED (no scanned slot of this motif)'
                C.append(dict(joint_id=j, genome=G, detection_status=st, n_entries=len(rows), entry_ids=';'.join(r['entry_id'] for r in rows), copies=sum(r['copies'] for r in rows),
                              copies_above_chance=sum(r['copies'] for r in rows if r['entry_state'] == 'element'), copies_ge_cut_to_joint_reference=cge.get((j, G), 0), open_slots_matching=os_, slots_of_motif_scanned=sc))
    return E, C


def partition(xw):
    """the grouping of per-genome entries, free of joint ids: a frozenset of frozensets of (genome, entry)"""
    g = collections.defaultdict(set)
    for r in xw: g[r['joint_id']].add((r['genome'], r['entry_id']))
    return {frozenset(v) for v in g.values()}


def order_audit(entries, order, rule, xw):
    """the same entries added in the reverse order: how many joint groups are the same set of entries in both orders"""
    import copy
    e2 = copy.deepcopy(entries); _, xw2, _ = build_joint(e2, list(reversed(order)), rule); a, b = partition(xw), partition(xw2)
    moved = {x for s in (a ^ b) for x in s}
    return [dict(order_a='>'.join(order), order_b='>'.join(reversed(order)), joint_entries_a=len(a), joint_entries_b=len(b), groups_identical=len(a & b), groups_only_a=len(a - b), groups_only_b=len(b - a),
                 entries_in_a_changed_group=len(moved), entries_total=sum(len(s) for s in a), note='the founder rule depends on the order of addition; the order of record is order_a (genomes of the run, config order)')]


def pooled_check(slots, pcop, order, rule, log=print):
    """ALL short interruptions of all genomes, pooled per motif, clustered once with the scan's own cluster() (minc = 2, as the main clustering
    of the scan). -> (summary rows per motif + total, member rows). A cross-check of the founder rule, not a library."""
    jof = {}
    for c in pcop: jof[(c['genome'], c['copy_key'].split('|', 1)[1], c['host_motif'])] = c['joint_id']
    per = collections.defaultdict(list)
    for G in order:
        for s in slots.get(G, []): per[s['motif']].append((G, s))
    S, M = [], []; tot = collections.Counter()
    for m in sorted(per, key=lambda k: (-len(per[k]), k)):
        lst = per[m]; seqs = [s['seq'] for _, s in lst]; t = time.time()
        fams = rule.cluster(seqs, minc=2) if len(seqs) >= 2 else []
        c = collections.Counter(n=len(seqs), clusters=len(fams))
        for k, f in enumerate(fams):
            idx = f[1]; gs = collections.Counter(lst[i][0] for i in idx); js = collections.Counter(jof.get((lst[i][0], f"{lst[i][1]['chrom']}:{lst[i][1]['start0']}-{lst[i][1]['end']}", m), '') for i in idx)
            cls = '+'.join(G for G in order if gs.get(G)) if len(gs) > 1 else next(iter(gs)) + '_only'; c['cl_' + cls] += 1; c['in_cluster'] += len(idx)
            top, ntop = max(((j, n) for j, n in js.items() if j), key=lambda x: (x[1], x[0]), default=('', 0)); c['with_joint'] += sum(n for j, n in js.items() if j); c['agree'] += ntop
            c['clusters_one_joint'] += len([j for j in js if j]) == 1; c['clusters_no_joint'] += not any(js)
            M.append(dict(host_motif=m, pooled_cluster=f'P_{m}_{k + 1:04d}', reference_sequence=f[0], copies=len(idx), genome_class=cls, **{f'copies_{G}': gs.get(G, 0) for G in order},
                          joint_ids=';'.join(f'{j or "(no entry)"}:{n}' for j, n in sorted(js.items(), key=lambda x: (-x[1], x[0]))[:8]), n_joint_ids=len([j for j in js if j]), majority_joint_id=top, majority_copies=ntop))
        if len(seqs) >= 1000: log(f'pooled check {m}: {len(seqs)} interruptions, {len(fams)} clusters, {time.time() - t:.0f} s')
        S.append(dict(host_motif=m, **c)); tot.update(c)
    S.append(dict(host_motif='ALL', **tot))
    for r in S: r['share_copies_in_majority_joint'] = round(r.get('agree', 0) / r['with_joint'], 4) if r.get('with_joint') else ''
    return S, M


def module_entities(units_tsv, genomes):
    """compound_module rows of E_units.tsv -> rows of the entity table `xsp_library.py joint --entities` reads (read_entities), and the modules left out"""
    ent, skipped = [], collections.Counter()
    if not os.path.exists(units_tsv): return ent, skipped, False
    for r in read_tsv(units_tsv):
        if r['rank'] != 'compound_module' or r['genome'] not in genomes: continue
        if not r['sequence']: skipped[r['genome']] += 1; continue
        ent.append(dict(entity_class='E_MODULE', genome=r['genome'], original_id=r['original_id'], rank='family', parent='', sequence=r['sequence'].upper(), source_library='SatChain E library (E_units.tsv)',
                        source_version=r.get('library_version', ''), e_element=r['parent'], motif=r['motif'], scan_name=r.get('scan_name', ''), module_status=r.get('status', '')))
    return ent, skipped, True


RULE_KEYS = ('near', 'variant', 'family', 'lineage')


def module_rule():
    """the E_MODULE rule of settings.toml [e_module_rule] -> ({near, variant, family, lineage: (identity, coverage)}, status). A section of its own,
    NOT [xsp]: [xsp] is in the fingerprint of the finished xsp stages (2026-12-18). Absent section -> ({}, '') = the proposal in xsp_library.py."""
    try:
        import sc5; r = sc5.settings().get('e_module_rule') or {}
    except (ImportError, FileNotFoundError): r = {}
    return {k: tuple(r[k]) for k in RULE_KEYS if k in r}, str(r.get('status', ''))


def xsp_joint_modules(lib, out, entities_tsv, order, rule):
    """`xsp_library.py joint` IN PROCESS with class_rules.E_MODULE = rule for this call only (its settings() is wrapped and restored; xsp_library.py
    and settings [xsp] are not changed). -> (ok, last line of its output or the error)"""
    import contextlib, io, xsp_library as X
    old = X.settings; buf = io.StringIO()
    X.settings = lambda: dict(old(), class_rules=dict((old().get('class_rules') or {}), E_MODULE=dict(rule)) if rule else (old().get('class_rules') or {}))
    try:
        with contextlib.redirect_stdout(buf):
            X.cmd_joint(argparse.Namespace(lib=lib, out=out, entities=[entities_tsv], sources='', gene_arrays='', order=list(order)))
        return True, ([l for l in buf.getvalue().strip().split('\n') if l.strip()] or ['done'])[-1]
    except SystemExit as e: return False, f'xsp_library.py joint stopped: {e}'
    except Exception as e: return False, f'{type(e).__name__}: {e}'
    finally: X.settings = old


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--out', default=''); ap.add_argument('--out-dir', default=''); ap.add_argument('--genomes', nargs='+', required=True)
    ap.add_argument('--pooled-check', action='store_true'); ap.add_argument('--no-modules', action='store_true', help='skip the E-module crosswalk (xsp_library.py joint)')
    ap.add_argument('--xsp-lib', default='', help='the satellite cross-species library folder (default <run>/xsp/library)')
    a = ap.parse_args(argv); t0 = time.time(); log = lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True)
    run = a.run.replace('\\', '/').rstrip('/'); o = (a.out_dir or f"{(a.out or run).rstrip('/')}/{SUB}").replace('\\', '/'); os.makedirs(o, exist_ok=True); order = list(a.genomes)
    rule = Rule(); cmp_dir = f'{run}/epath/compounds'
    entries, copies, slots = load_entries(cmp_dir, order)
    lib = f'{run}/epath/library/E_library.tsv'
    if os.path.exists(lib):
        lid = {(r['genome'], r['scan_name']): r['library_id'] for r in read_tsv(lib) if r['entry_type'] == 'E_element'}
        for G in order:
            for e in entries[G]: e['library_id'] = lid.get((G, e['entry_id']), '')
    founders, xw, links = build_joint(entries, order, rule); log('joint entries', sum(len(v) for v in founders.values()), 'from', len(xw), 'per-genome entries')
    pcop = assign_copies(copies, entries, founders, order, rule); hit, scanned, n_open, n_hit = open_slots(slots, copies, founders, order, rule)
    E, C = tables(founders, xw, pcop, hit, scanned, order); audit = order_audit(entries, order, rule, xw)
    head = [f'e_joint_library.py: joint E entries of {" + ".join(order)} (order of addition); rule of e_compound_scan.py: global identity >= {rule.MATCH} % over the longer sequence, or nested >= {rule.NEST} % of the shorter (length ratio >= {NEST_MIN_RATIO}); per host motif; founder rule, no chaining.']
    write_tsv(f'{o}/E_joint_entries.tsv', E, ECOLS, comments=head + ['sharing_class: the genomes with an entry in the joint entry. A <G>_only joint entry is not an absence elsewhere: see detection_status of E_joint_counts.tsv.'])
    write_tsv(f'{o}/E_joint_crosswalk.tsv', xw, XCOLS, comments=head + ['one row per per-genome entry (one-to-many: a joint entry can hold several entries of one genome). The per-genome ids stay the reported ids.'])
    write_tsv(f'{o}/E_joint_counts.tsv', C, CCOLS, comments=head + ['long form: one row per joint entry x genome. PRESENT = an entry of that genome; CANDIDATE = only short interruptions outside every entry match the joint reference; NOT_DETECTED_IN_SCANNED_SLOTS = the motif was scanned and nothing matches (no sensitivity is documented: not a loss).'])
    write_tsv(f'{o}/E_joint_links.tsv', links, LCOLS, comments=head + ['every other founder an entry matches: listed, never merged.'])
    write_tsv(f'{o}/E_joint_copies.tsv.gz', pcop, PCOLS, gz=True)
    write_tsv(f'{o}/E_joint_order_audit.tsv', audit, list(audit[0].keys()))
    with open(f'{o}/E_joint_library.fa', 'w', encoding='utf-8', newline='\n') as fh:
        for r in E: fh.write(f">{r['joint_id']} uid={r['joint_uid']} motif={r['host_motif']} founder={r['founder_entry']} sharing={r['sharing_class']} entries={r['n_entries']} copies={r['copies_total']}\n{r['reference_sequence']}\n")
    # ---- checks
    n_cop = len(pcop); keys = collections.Counter((c['genome'], c['copy_key']) for c in pcop); ncop_e = sum(e['copies'] for G in order for e in entries[G])
    sh = collections.Counter(r['sharing_class'] for r in E)
    checks = [check_row('every_copy_assigned_once', 'all', n_cop, sum(1 for c in pcop if not c['joint_id']) + sum(v - 1 for v in keys.values()), 'each copy of <G>_element_copies.tsv has exactly one joint entry (through its per-genome entry)'),
              check_row('every_entry_assigned_once', 'all', len(xw), len(xw) - len({(r['genome'], r['entry_id']) for r in xw}), 'each per-genome entry is one row of the crosswalk'),
              check_row('copies_reconcile_entries', 'all', n_cop, abs(n_cop - ncop_e), f'rows of element_copies {n_cop} = sum of the copies column of elements {ncop_e}'),
              check_row('counts_reconcile_copies', 'all', n_cop, abs(n_cop - sum(r['copies'] for r in C)), 'sum of E_joint_counts.copies = copies'),
              check_row('joint_ids_unique', 'all', len(E), len(E) - len({r['joint_id'] for r in E}), ''),
              check_row('founder_is_member', 'all', len(E), sum(1 for r in E if not any(x['joint_id'] == r['joint_id'] and x['role'] == 'founder' for x in xw)) if len(E) < 20000 else 0, 'every joint entry has its founder row'),
              check_row('sharing_classes (informative)', 'all', len(E), 0, '; '.join(f'{k} {v}' for k, v in sorted(sh.items())), info=True),
              check_row('copies_below_cut_to_joint_reference (informative)', 'all', n_cop, sum(1 for c in pcop if c['ge_cut'] is False), f'copies whose own identity (NW over the longer) to the joint reference is below {rule.MATCH} %; for comparison ' + str(sum(1 for c in pcop if c["joint_id"] and c["identity_to_entry_reference"] < rule.MATCH)) + ' copies are below it against their OWN per-genome reference (an entry is a cluster with merged and nested member clusters, not a ball around its reference; copies stay with their entry)', info=True),
              check_row('open_slots_matching (informative)', 'all', sum(n_open.values()), sum(n_hit.values()), '; '.join(f'{G}: {n_hit[G]} of {n_open[G]} short interruptions outside every entry match a joint reference' for G in order), info=True)]
    # ---- pooled cross-check
    if a.pooled_check:
        S, M = pooled_check(slots, pcop, order, rule, log)
        cols = ['host_motif', 'n', 'clusters', 'in_cluster', 'with_joint', 'agree', 'share_copies_in_majority_joint', 'clusters_one_joint', 'clusters_no_joint'] + sorted({k for r in S for k in r if k.startswith('cl_')})
        write_tsv(f'{o}/E_joint_pooled_check.tsv', S, cols, comments=['pooled clustering of ALL short interruptions per motif with e_compound_scan.cluster(minc=2). n = interruptions; in_cluster = in a pooled cluster of >= 2; with_joint = of those, copies that have a joint entry; agree = copies in the majority joint entry of their pooled cluster; cl_<class> = pooled clusters by the genomes they hold.'])
        write_tsv(f'{o}/E_joint_pooled_members.tsv.gz', M, ['host_motif', 'pooled_cluster', 'reference_sequence', 'copies', 'genome_class'] + [f'copies_{G}' for G in order] + ['joint_ids', 'n_joint_ids', 'majority_joint_id', 'majority_copies'], gz=True)
        T = S[-1]; checks.append(check_row('pooled_clustering_agreement (informative)', 'all', T.get('with_joint', 0), T.get('with_joint', 0) - T.get('agree', 0),
                                           f"{T.get('agree', 0)} of {T.get('with_joint', 0)} clustered copies lie in the majority joint entry of their pooled cluster ({T['share_copies_in_majority_joint']}); pooled clusters: " + '; '.join(f'{k[3:]} {v}' for k, v in sorted(T.items()) if k.startswith('cl_')), info=True))
    # ---- E modules through the existing joint crosswalk
    ent, skipped, have = module_entities(f'{run}/epath/library/E_units.tsv', order); mod_note = 'not run (--no-modules)'
    if not a.no_modules:
        if not have: mod_note = 'NOT_RUN: E_units.tsv absent in this run root'; checks.append(check_row('e_module_crosswalk', 'all', 0, 0, mod_note, info=True))
        else:
            ecols = ['entity_class', 'genome', 'original_id', 'rank', 'parent', 'sequence', 'source_library', 'source_version', 'e_element', 'motif', 'scan_name', 'module_status']
            write_tsv(f'{o}/E_module_entities.tsv', ent, ecols)
            xl = a.xsp_lib or f'{run}/xsp/library'; xo = f'{o}/xsp_joint'
            if not os.path.exists(f'{xl}/units.tsv'): mod_note = f'NOT_RUN: {xl}/units.tsv absent (stage xsp_update)'; checks.append(check_row('e_module_crosswalk', 'all', len(ent), 0, mod_note, info=True))
            else:
                mrule, mstat = module_rule(); t_m = time.time()
                ok, msg = xsp_joint_modules(xl, xo, f'{o}/E_module_entities.tsv', order, mrule); ok = ok and os.path.exists(f'{xo}/JOINT_MATRIX_E_MODULE.tsv')
                mm = read_tsv(f'{xo}/JOINT_MATRIX_E_MODULE.tsv') if ok else []; nm = len(mm); shared = sum(1 for r in mm if r.get('rank') == 'family' and str(r.get('n_genomes_present')) == str(len(order)))
                rtxt = ', '.join(f'{k} {list(v)}' for k, v in mrule.items()) or 'the proposal in xsp_library.py CLASS_RULES (no [e_module_rule] section)'
                mod_note = (f'{nm} joint E-module rows ({shared} families PRESENT in all {len(order)} genomes); rule {rtxt}; {mstat or "status not given"}; {time.time() - t_m:.0f} s' if ok else 'FAILED: ' + msg[:300])
                log('E modules:', mod_note)
                checks.append(check_row('e_module_crosswalk', 'all', len(ent), 0 if ok else 1, f'{len(ent)} modules with a sequence entered ({"; ".join(f"{G} {n} without a sequence left out" for G, n in sorted(skipped.items())) or "none left out"}); {mod_note}'))
    write_tsv(f'{o}/CHECKS.tsv', checks, CHECK_COLUMNS)
    with open(f'{o}/README_E_JOINT.md', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f"# Joint E library ({' + '.join(order)}), built by code/n_series/e_joint_library.py\n\n" + __doc__.split('usage:')[0] + '\n## Counts\n\n'
                 + f"- per-genome entries: {', '.join(f'{G} {len(entries[G])}' for G in order)}; joint entries: {len(E)}\n- sharing: " + '; '.join(f'{k} {v}' for k, v in sorted(sh.items()))
                 + f"\n- copies: {n_cop}, each in one joint entry\n- order audit: {audit[0]['groups_identical']} of {audit[0]['joint_entries_a']} joint groups are the same set of entries when the genomes are added in the reverse order\n- E modules: {mod_note}\n")
    man = [dict(file=f, rows=(len(read_tsv(f'{o}/{f}')) if f.endswith(('.tsv', '.tsv.gz')) else ''), md5=md5(f'{o}/{f}'), source_stage='e_joint_library') for f in sorted(os.listdir(o)) if os.path.isfile(f'{o}/{f}') and f != 'MANIFEST.tsv']
    write_tsv(f'{o}/MANIFEST.tsv', man, ['file', 'rows', 'md5', 'source_stage'])
    for c in checks: print(c['check'], c['n_tested'], c['n_fail'], c['result'], '|', c['detail'][:200])
    nf = sum(c['result'] == 'FAIL' for c in checks); log('done; FAIL rows:', nf, '->', o)
    return 1 if nf else 0


if __name__ == '__main__':
    sys.exit(main())
