#!/usr/bin/env python3
"""satlib_labels.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 5, 'satDNA library'): the family library of
the definitions with the evidence label and the two size bins as COLUMNS. The library is not cut and no existing column changes: the
output is a labelled COPY of <defs_final>/<G>/families.tsv (every family, same rows, same order, same columns, new columns appended).

New columns (a family value is a summary of its member classes, weighted by copies; classes_families.tsv gives class -> family and copies):
  evidence_label            label of most copies. A tie is written 'tie:<a>|<b>' and a family without a labelled class 'no_class_row';
                            nothing is resolved silently.
  evidence_label_state      uniform (one label) | mixed (several labels; see copies_by_label) | tie | not_computed (the evidence tables
                            of fork_evidence.py are absent) | no_class_row
  evidence_label_copy_share share of the family's copies that carry evidence_label
  n_classes_by_label        '<label>:<classes>;...' (all labels, most classes first)
  copies_by_label           '<label>:<copies>;...'
  size_bin_legacy_v49, size_bin_design      size bin of most copies under each rule set of sizerule.py (micro / mini / satellite), from
                            the PRIMITIVE period of each class consensus; a report column, never a path
  size_bin_state_legacy_v49, size_bin_state_design, copies_by_size_bin_legacy_v49, copies_by_size_bin_design     as for the label
Also writes class_labels.tsv: one row per class with its family, copies, label and bins (the join the family values come from).

Reads  <defs>/<G>/families.tsv, classes_families.tsv; <fork-root>/<G>/evidence_classes.tsv (or, said aloud, route_classes.tsv with
       evidence_label = not_computed).
Writes <out>/<G>/families_labelled.tsv, class_labels.tsv, sources.tsv
       <out>/satDNA_library.tsv, satDNA_library.fa, MANIFEST.tsv: the same families (ALL of them, every genome of the call) in the form
       shared with the E library (e_library.py): first columns library_id, entry_type, genome, sequence, length_bp, copies,
       evidence_label, size_bin_legacy_v49, size_bin_design, status, source_table; manifest columns file, rows, md5, source_stage,
       library, version. The two libraries are built in parallel on the same full input and both feed rejoin_layers.py.
usage: satlib_labels.py [--genomes G ...] [--defs <dir>] [--fork-root <dir>] [--out <dir>]
       (defaults: genomes of the call; settings defs_final; <run>/fork; <run>/satlib_labels)"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layers_common as LC


LABEL_CHECK = {'compound_module': 'FE1_module_test'}      # evidence label -> the check of fork_evidence that validates it (same map as gates_layers.LABEL_METHODS)


def majority(cnt, empty):
    """(value, state, share) of a Counter of copies per value"""
    c = {k: v for k, v in cnt.items() if v > 0}
    if not c: return empty, empty, ''
    tot = sum(c.values()); top = max(c.values()); best = sorted(k for k, v in c.items() if v == top)
    if len(best) > 1: return 'tie:' + '|'.join(best), 'tie', round(top / tot, 3)
    return best[0], 'uniform' if len(c) == 1 else 'mixed', round(top / tot, 3)


def fmt(cnt): return ';'.join(f'{k}:{v}' for k, v in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0])))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--defs', default=''); ap.add_argument('--fork-root', default=''); ap.add_argument('--out', default='')
    a = ap.parse_args(); GEN = a.genomes or sc5.genomes()
    D = a.defs or sc5.path('defs_final'); FR = a.fork_root or f'{sc5.run_root()}/fork'; OUT = a.out or f'{sc5.run_root()}/satlib_labels'
    LIBR, FA, LIBCOLS = [], [], []; ver = str(sc5.switch('library_version', '') or 'unversioned')
    for G in GEN:
        SRC = LC.Sources(); od = LC.norm(os.path.join(OUT, G)); os.makedirs(od, exist_ok=True)
        pf, pc = os.path.join(D, G, 'families.tsv'), os.path.join(D, G, 'classes_families.tsv')
        if not (os.path.exists(pf) and os.path.exists(pc)): sys.exit(f'!! {G}: {pf} or classes_families.tsv missing: the labels are added to the family library of the definitions (stage defs5_apply)')
        cols = LC.header(pf); fams = LC.rd(pf); cf = LC.rd(pc); SRC.add(G, 'families', pf, rows_in_file=len(fams)); SRC.add(G, 'classes_families', pc, rows_in_file=len(cf))
        state, ECL, _ = LC.load_evidence(os.path.join(FR, G), G, SRC, LC.Scope(['(classes only: no segment is kept)']))
        nl = collections.defaultdict(collections.Counter); cl = collections.defaultdict(collections.Counter); bins = {r: collections.defaultdict(collections.Counter) for r in ('legacy_v49', 'design')}
        nbins = {r: collections.defaultdict(collections.Counter) for r in ('legacy_v49', 'design')}; nempty = collections.Counter()
        CL = []; nomatch = 0
        # promotion of a label (2026-11-29, author: no failed or unvalidated evidence in the authoritative catalogue): a label that rests on a
        # method reads the per-cell validation of that method in fork/<G>/evidence_validation_cells.tsv of THIS run (every micro-motif range must
        # validate). evidence_label is unchanged (FE1: the primary label stays); evidence_label_promoted is the label a catalogue may show.
        CHK = {}; nlp = collections.defaultdict(collections.Counter); clp = collections.defaultdict(collections.Counter)
        for v_ in LC.rd(os.path.join(FR, G, 'evidence_validation_cells.tsv')):
            if v_['kind'] in ('POS', 'NEG'): CHK[v_['check']] = 'FAILED_VALIDATION' if v_['within_limit'] != 'yes' or CHK.get(v_['check']) == 'FAILED_VALIDATION' else 'VALIDATED'
        for r in cf:
            f = r['family']; n = int(float(r.get('copies') or 0)); ev = ECL.get((r['set'], r['array_id'], r['monomer_class'])); nempty[f] += (r.get('copies') or '') == ''
            if ev is None: nomatch += 1; lab = 'no_evidence_row'; bl = bd = ''; per = ''
            else:
                lab = ev.get('evidence_label') or 'no_label'; per = ev.get('primitive_period_bp', ''); bl, bd = ev.get('size_bin_legacy_v49', ''), ev.get('size_bin_design', '')
                if not bl or not bd: bl, bd = LC.size_bins(per)
            plab = lab if lab not in LABEL_CHECK or CHK.get(LABEL_CHECK[lab]) == 'VALIDATED' else f'not_promoted ({lab}: check {LABEL_CHECK[lab]} {CHK.get(LABEL_CHECK[lab], "PROVISIONAL: no validation cells")})'
            nlp[f][plab] += 1; clp[f][plab] += n
            nl[f][lab] += 1; cl[f][lab] += n
            bins['legacy_v49'][f][bl or 'unknown'] += n; bins['design'][f][bd or 'unknown'] += n; nbins['legacy_v49'][f][bl or 'unknown'] += 1; nbins['design'][f][bd or 'unknown'] += 1
            CL.append(dict(genome=G, set=r['set'], array_id=r['array_id'], monomer_class=r['monomer_class'], family=f, subfamily=r.get('subfamily', ''), copies=n, unit_bp=r.get('length_bp', ''),
                           primitive_period_bp=per, evidence_label=lab, size_bin_legacy_v49=bl, size_bin_design=bd, evidence_label_promoted=plab))
        new = ['evidence_label', 'evidence_label_state', 'evidence_label_copy_share', 'evidence_label_basis', 'n_classes_by_label', 'copies_by_label', 'size_bin_legacy_v49', 'size_bin_state_legacy_v49',
               'copies_by_size_bin_legacy_v49', 'size_bin_design', 'size_bin_state_design', 'copies_by_size_bin_design', 'evidence_label_promoted', 'copies_by_label_promoted']
        clash = [c for c in new if c in cols]
        if clash: sys.exit(f'!! {pf} already has the columns {clash}: an existing column is never overwritten')
        for r in fams:
            # weight = copies; a family whose classes carry NO copy at all (0 or an empty field in classes_families.tsv) is summarised by its
            # number of classes, and the basis says so (review finding 12: zero-copy classes must not vanish from the majority)
            f = r['family']; bycopy = sum(cl[f].values()) > 0; basis = 'copies' if bycopy else 'classes (no copy count for this family)' if nl[f] else ''
            if nempty[f]: basis += f'; {nempty[f]} classes with an empty copies field counted as 0 copies'
            lab, st, sh = majority(cl[f] if bycopy else nl[f], 'no_class_row')
            if state == 'fallback' and st != 'no_class_row': st = 'not_computed'
            elif lab == 'no_evidence_row' or (st == 'tie' and 'no_evidence_row' in lab): st = 'no_evidence'      # a missing evidence row is not a label (finding 20)
            r.update(evidence_label=lab, evidence_label_state=st, evidence_label_copy_share=sh, evidence_label_basis=basis, n_classes_by_label=fmt(nl[f]), copies_by_label=fmt(cl[f]))
            r.update(evidence_label_promoted=majority(clp[f] if bycopy else nlp[f], 'no_class_row')[0], copies_by_label_promoted=fmt(clp[f]))
            for rule in ('legacy_v49', 'design'):
                w = bins[rule][f] if bycopy else nbins[rule][f]
                b, bs, _ = majority(w, 'no_class_row'); r['size_bin_' + rule] = b; r['size_bin_state_' + rule] = bs; r['copies_by_size_bin_' + rule] = fmt(bins[rule][f])
        # no comment lines: the copy must be readable by every reader of families.tsv (the state of the evidence tables is in sources.tsv and in the columns)
        LC.wr(os.path.join(od, 'families_labelled.tsv'), cols + new, fams)
        LC.wr(os.path.join(od, 'class_labels.tsv'), ['genome', 'set', 'array_id', 'monomer_class', 'family', 'subfamily', 'copies', 'unit_bp', 'primitive_period_bp', 'evidence_label', 'size_bin_legacy_v49', 'size_bin_design', 'evidence_label_promoted'], CL)
        # the same family library in the form shared with the E library (layers_common.LIB_KEY): every family, no selection by label or size
        prep = os.path.join(D, G, 'family_representatives.fa'); rep = {}; name = None
        if os.path.exists(prep):
            for l in open(prep, encoding='utf-8'):
                l = l.strip()
                if l.startswith('>'): name = l[1:].split()[0]; rep[name] = ''
                elif l and name: rep[name] += l.upper()
        SRC.add(G, 'family_representatives', prep, rows_in_file=len(rep), note='' if os.path.exists(prep) else 'absent: satDNA_library.tsv and .fa have NO sequence for this genome')
        SRC.write(os.path.join(od, 'sources.tsv'))
        for r in fams:
            f = r['family']; s = rep.get(f, '')
            LIBR.append(dict(r, library_id=f, entry_type='satDNA_family', genome=G, sequence=s, length_bp=len(s) if s else r.get('rep_length_bp', ''), copies=sum(cl[f].values()), source_table=f'{G}/families_labelled.tsv'))
            if s: FA.append((f, f"satDNA_family genome={G} evidence_label={r['evidence_label']} size_bin_legacy_v49={r['size_bin_legacy_v49']} size_bin_design={r['size_bin_design']} status={r.get('status', '')}", s))
        LIBCOLS[:] = LC.LIB_KEY + [c for c in cols + new if c not in LC.LIB_KEY]
        c = collections.Counter(r['evidence_label_state'] for r in fams); dis = sum(1 for r in fams if r['size_bin_legacy_v49'] != r['size_bin_design'])
        print(f'{G}: {len(fams)} families labelled ({fmt(c)}); size bin differs between the rule sets for {dis} families; classes without an evidence row: {nomatch} of {len(cf)}; {od}/families_labelled.tsv', flush=True)
    # a call for some genomes keeps the families of the other genomes already in the joint library (review finding 20)
    oldL = LC.other_genome_rows(os.path.join(OUT, 'satDNA_library.tsv'), GEN); oldF = []; OTHER = sorted({r['genome'] for r in oldL})
    if oldL and os.path.exists(os.path.join(OUT, 'satDNA_library.fa')):
        for l in open(os.path.join(OUT, 'satDNA_library.fa'), encoding='utf-8'):
            if l.startswith('>'): oldF.append([l[1:].split()[0], l[1:].strip().split(' ', 1)[-1], ''])
            elif oldF: oldF[-1][2] += l.strip()
        oldF = [tuple(x) for x in oldF if any(f'genome={g} ' in x[1] + ' ' for g in OTHER)]
    if oldL: print(f'joint library: families of {OTHER} kept from the existing satDNA_library.tsv (not in this call)', flush=True)
    LIBR = oldL + LIBR; FA = oldF + FA
    LC.wr(os.path.join(OUT, 'satDNA_library.tsv'), LIBCOLS, LIBR)
    with open(os.path.join(OUT, 'satDNA_library.fa'), 'w', encoding='utf-8', newline='\n') as fh:
        for n, d, s in FA: fh.write(f'>{n} {d}\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n')
    man = [dict(file='satDNA_library.tsv', rows=len(LIBR)), dict(file='satDNA_library.fa', rows=len(FA))] + [dict(file=f'{G}/{n}', rows=LC.nrows(os.path.join(OUT, G, n))) for G in OTHER + GEN for n in ('families_labelled.tsv', 'class_labels.tsv')
                                                                                                             if os.path.exists(os.path.join(OUT, G, n))]
    for m in man: m.update(md5=LC.md5(os.path.join(OUT, m['file'])), source_stage='satlib_labels', library='satDNA', version=ver)
    LC.wr(os.path.join(OUT, 'MANIFEST.tsv'), LC.MANIFEST_COLS, man)
    print(f'-> {LC.norm(OUT)}/satDNA_library.tsv ({len(LIBR)} families, all genomes of the call), satDNA_library.fa, MANIFEST.tsv (library version {ver}; same form as the E library)', flush=True)


if __name__ == '__main__':
    main()
