#!/usr/bin/env python3
"""fork_split.py (SatChain v5.0, 2026-11-26; NEW; revised the same day): the PATH TABLES of the fork.

The fork is NON-EXCLUSIVE (author decision 2026-11-21; docs/SPEC_fork_evidence_layers_v5.0.md). There is no mode: the chain always
runs on everything.
  satDNA path      <run>/out/<prefix>_satellites/ and <run>/new03_<G>/   ALL step-03 copies, byte-identical to step 03: the tables
                                                                        the definitions, the catalogue and the architecture read
  sink             <run>/fork/<G>/unrouted_segments.tsv                  segments without a confident copy or below the tandem floor
The E way does not read a view chosen by unit size: it reads every tract of every array (e_seed_tracts.py). Labels come from
fork_evidence.py (sequence evidence), never from length. (A small-unit view fork/<G>/small_lane existed until review no. 10: nothing read it.) A reader who wants only the large units filters the FINAL tables (report_views.py, setting report_views); nothing
is removed upstream.
(The first build of 2026-11-26 had --mode split: 100 bp decided one exclusive lane per copy. That was not the design and is removed.)
Tables written per set: 03_monomer_copies.tsv, 03_array_consensus.tsv, and unchanged copies of 03_array_status.tsv,
03_architecture.tsv, 03_unit_reduction.tsv, 03_subunit_slots.tsv, SWITCHES_*.txt, 03k_*.tsv, 03_rebuild_ledger.tsv,
03_decomposition_iterations.tsv. The untouched step-03 tables stay in <run>/s03_pristine/.
usage: fork_split.py --genome G --pristine <run>/s03_pristine/<G> --route <run>/fork/<G>/route_segments.tsv
                     --sat existing=<dir> --sat new=<dir> --sink <run>/fork/<G>"""
import argparse, collections, csv, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sizerule

csv.field_size_limit(1 << 30); TAB = '\t'
SIDE = ['03_array_status.tsv', '03_architecture.tsv', '03_unit_reduction.tsv', '03_subunit_slots.tsv', '03k_candidates.tsv', '03k_library.tsv', '03_rebuild_ledger.tsv', '03_decomposition_iterations.tsv']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--pristine', required=True); ap.add_argument('--route', required=True)
    ap.add_argument('--sat', action='append', required=True, help='set=<satDNA-path folder>'); ap.add_argument('--sink', required=True)
    a = ap.parse_args(); G = a.genome; sat = dict(x.split('=', 1) for x in a.sat); os.makedirs(a.sink, exist_ok=True)
    rc_path = os.path.join(os.path.dirname(a.route), 'route_classes.tsv'); ROUTE = list(csv.DictReader(open(rc_path, encoding='utf-8'), delimiter=TAB))
    rule = ROUTE[0]['size_rule'] if ROUTE else sizerule.active(); summ = []; tot = collections.Counter()
    if ROUTE and rule != sizerule.active(): sys.exit(f'!! fork_split: the size-bin table was made with size rule {rule}, the settings now say {sizerule.active()}: rerun stage fork')
    for st, satdir in sat.items():
        src = os.path.join(a.pristine, st); os.makedirs(satdir, exist_ok=True)
        lane = {(r['array_id'], r['monomer_class']): r['lane'] for r in ROUTE if r['set'] == st}     # size bin of the class, from the size-bin table, never recomputed here
        n = collections.Counter(); bp = collections.Counter(); used = collections.defaultdict(set)
        with open(os.path.join(src, '03_monomer_copies.tsv'), encoding='utf-8', newline='') as fi, \
             open(os.path.join(satdir, '03_monomer_copies.tsv.tmp'), 'w', encoding='utf-8', newline='') as fs:
            head = fi.readline(); fs.write(head); h = head.rstrip('\r\n').split(TAB)
            ja, jk, jl = h.index('array_id'), h.index('monomer_class'), h.index('observed_length_bp'); cut = max(ja, jk, jl) + 1
            for line in fi:
                f = line.rstrip('\r\n').split(TAB, cut); key = (f[ja], f[jk]); ln = lane.get(key)
                if ln is None: sys.exit(f'!! fork_split {G} {st}: copy of class {key} is not in the size-bin table (route_classes.tsv): rerun stage fork')
                n['in'] += 1; n[ln] += 1; bp[ln] += int(f[jl] or 0); used[ln].add(key)
                fs.write(line)                              # EVERY copy stays on the satDNA path
        if n['satDNA'] + n['small'] != n['in']: sys.exit(f'!! fork_split {G} {st}: {n["in"]} copies in, {n["satDNA"] + n["small"]} with a size bin: stop')
        os.replace(os.path.join(satdir, '03_monomer_copies.tsv.tmp'), os.path.join(satdir, '03_monomer_copies.tsv'))
        shutil.copy2(os.path.join(src, '03_array_consensus.tsv'), os.path.join(satdir, '03_array_consensus.tsv'))
        for d in (satdir,):
            for f in SIDE + [x for x in os.listdir(src) if x.startswith('SWITCHES_')]:
                if os.path.exists(os.path.join(src, f)): shutil.copy2(os.path.join(src, f), os.path.join(d, f))
        for ln in ('satDNA', 'small'):      # lane = size bin of the unit, a REPORT row only: 'satDNA' = sat_min bp or more, 'small' = micro or mini
            summ.append([G, st, rule, ln, n[ln], bp[ln], len(used[ln]), len({k[0] for k in used[ln]})]); tot[ln] += n[ln]
        summ.append([G, st, rule, 'all (copies read)', n['in'], bp['satDNA'] + bp['small'], len(lane), len({k[0] for k in lane})]); tot['in'] += n['in']
        summ.append([G, st, rule, 'path: satDNA (copies written)', n['in'], bp['satDNA'] + bp['small'], '', ''])
        print(f'{G} {st}: {n["in"]} copies, all on the satDNA path; unit >= sat_min {n["satDNA"]} ({bp["satDNA"] / 1e6:.2f} Mb), micro or mini {n["small"]} ({bp["small"] / 1e6:.2f} Mb)')
    with open(os.path.join(a.sink, 'lane_summary.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('genome\tset\tsize_rule\tlane\tcopies\tcopy_bp\tclasses\tarrays\n'); [fh.write(TAB.join(map(str, r)) + '\n') for r in summ]
    nu = 0; ubp = collections.Counter()
    with open(a.route, encoding='utf-8') as fi, open(os.path.join(a.sink, 'unrouted_segments.tsv'), 'w', encoding='utf-8', newline='\n') as fo:
        head = fi.readline(); fo.write(head); h = head.rstrip('\n').split(TAB); ir, iy, isp = h.index('route'), h.index('reason'), h.index('span_bp')
        for line in fi:
            f = line.rstrip('\n').split(TAB)
            if f[ir] == 'unrouted': fo.write(line); nu += 1; ubp[f[iy].split(':')[0]] += int(f[isp] or 0)
    print(f'{G}: {nu} segments in the sink table -> {a.sink}/unrouted_segments.tsv (' + '; '.join(f'{k}: {v / 1e6:.2f} Mb' for k, v in ubp.most_common()) + ')')
    if tot['satDNA'] + tot['small'] != tot['in']: sys.exit('!! fork_split: size bins do not add up')


if __name__ == '__main__':
    main()
