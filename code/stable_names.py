#!/usr/bin/env python3
# v4.9b 2026-11-23 (author decision after the gdefs reconcile pilot: no merges + name fix; source = lane copy gdefs_reconcile_2026-11-23/code/stable_names_seedmatch.py;
# previous version stable_names.py.bak_2026-11-23_pre_seedmatch). ONE CHANGE:
# class match step 1 gets a 4th route before 'unmatched': a v4.8 class whose array now holds a detector-seed class (kind D, with a
# family) that is an integer sub-unit of it (length x k = v4.8 length within 10 %, k = 2..6) and >= MATCH_ID % circularly identical
# (shorter in the doubled longer) maps to that seed class ('seed sub-unit of the class') - the case 'K class of v4.8 replaced by a
# shorter detector seed in step 03 without a 03_unit_reduction row' found by the reconcile lane. Everything else is unchanged.
"""stable_names.py (2026-11-19, SatChain v4.9; definitions step 3b, between denovo_final.py and letter_homogeneity.py): keep the v4.8
family names where the sequence is the same, so names do not move between versions.

WHY. denovo_v3.py names a family after its reciprocal-best v4.5 family (famcirc, length ratio 0.8-1.25) or numbers it from 10001 by
confident bp; denovo_final.py numbers gap-cut pieces from 20001. Both depend on the run: a family whose monomer is now a sub-unit
(hidden multiple split by step 03, e.g. MacSat168 = 3 x 214 bp) loses its v4.5 match, and every numbered name can shift.

HOW (per haplotype). 1. CLASS MATCH, array by array: a v4.8 class (array, class) of a supported family goes to the v4.9 class of the
same array with the same name when their consensuses are >= MATCH_ID % circularly identical (both strands); else to the v4.9 class of
that array with the best identity >= MATCH_ID % among classes of length ratio 0.8-1.25; else, when step 03 of v4.9 reduced it
(03_unit_reduction.tsv, decision applied), to its sub-unit classes (the n-mer -> monomer case); else unmatched.
2. OVERLAP w(f9, f8) = confident bp (v4.9 good_bp) of the v4.9 classes of family f9 reached from classes of v4.8 family f8.
3. NAME. A v4.9 family keeps the v4.8 name f8 when f8 and f9 are each other's best partner (reciprocal), f8 gives >= MIN_SHARE of
the mapped bp of f9, and no second v4.8 family gives >= MERGE_SHARE of it (that is a MERGE: new number; the parts are listed). Simple
repeats (<G>SatMicro_*, <G>SatLowC_*) are named by content and are left as they are. Every other v4.9 family keeps its current name
unless that name is a v4.8 name (of another sequence) or already taken; then it gets a new number from NEW_FROM (30001, by confident
bp) = 'new in v4.9'. A v4.8 family that became an n-mer of the v4.9 monomer gets a note, e.g. 'MacSat168: 3-mer of 214 bp in v4.8'.
4. REWRITE the definition tables of <defs>/<G>/ in place (family, subfamily, letter, family_75, second_family, subfamily_1/2,
class_subfamily, name_source columns; first token of the FASTA headers); the files as written by denovo_final.py are kept once in
<defs>/<G>/prerename/ and every rerun starts from them (idempotent). families.tsv gets the column v48_name_note.
Outputs: <defs>/<G>/name_crosswalk.tsv (one row per v4.9 family: old name, new name, decision, v4.8 partner(s) and shares, note) and
<defs>/<G>/name_crosswalk_v48.tsv (one row per v4.8 family: where it went: kept / merged into / split / renamed / not found).
HAND DECISIONS (keyed by family name, F:/data/SatChain_classify/docs/decisions/hand_decisions.tsv): written to --hand-out with every
family looked up in the final v4.9 names; a name that is gone is mapped through the crosswalk (column family_v48 keeps the old one).
usage: stable_names.py [--defs DIR] [--prev DIR] [--root DIR] [--hand TSV] [--hand-out TSV] [--tags Gar,Mac]   (all found when omitted)"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, re, shutil, argparse, collections
import edlib
csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
MATCH_ID = 90.0; MIN_SHARE = 0.5; MERGE_SHARE = 0.25; NEW_FROM = 30001
NAMECOLS = ('family', 'subfamily', 'letter', 'family_75', 'second_family', 'subfamily_1', 'subfamily_2', 'class_subfamily')
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s): return s.translate(COMP)[::-1]
def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t')) if os.path.exists(p) else []
def circ_id(a, b):
    """identity of the shorter sequence placed anywhere in the doubled longer one, both strands (0-100)"""
    if not a or not b: return 0.0
    q, t = (a, b) if len(a) <= len(b) else (b, a); best = 0.0
    for tt in (t + t, rc(t) + rc(t)):
        r = edlib.align(q.upper(), tt.upper(), mode='HW', task='distance')
        if r['editDistance'] >= 0: best = max(best, 100.0 * (1 - r['editDistance'] / len(q)))
    return best


def seq_index(s9, usable, k=11, step=3):
    """2026-11-29 (author: names of record are kept by SEQUENCE, never by array id): k-mer index of the class consensuses of this run
    (every `step`-th k-mer of the circular sequence), to find the classes that carry the sequence of an older class wherever they are"""
    idx = collections.defaultdict(list)
    for c, q in s9.items():
        if c not in usable or len(q) < k: continue
        q = q.upper(); q2 = q + q[:k - 1]
        for i in range(0, len(q), step): idx[q2[i:i + k]].append(c)
    return idx


def seq_candidates(q, idx, k=11, top=12):
    """classes of this run sharing most k-mers with q (both strands, circular); the alignment decides afterwards"""
    if len(q) < k: return []
    hit = collections.Counter(); q = q.upper()
    for t in (q, rc(q)):
        t2 = t + t[:k - 1]
        for i in range(len(t)):
            for c in idx.get(t2[i:i + k], ()): hit[c] += 1
    return [c for c, _ in sorted(hit.items(), key=lambda kv: (-kv[1], kv[0]))[:top]]


def no_previous(G, a, D, why):
    """no older definitions for this genome (de novo run, or the folder is absent): the names of this run are the names of record.
    The crosswalk says so; nothing is renamed. The step passes structurally (author rule of 2026-11-29: an older tree is optional)."""
    fams = rd(os.path.join(D, 'families.tsv')); rows = [dict(genome=G, name_before=r['family'], name_final=r['family'], decision=why, confident_bp=r.get('confident_bp', ''),
                                                             rep_length_bp=r.get('rep_length_bp', ''), v48_partners='none', v48_name_note='') for r in fams]
    cols = ['genome', 'name_before', 'name_final', 'decision', 'confident_bp', 'rep_length_bp', 'v48_partners', 'v48_name_note']
    with open(os.path.join(D, 'name_crosswalk.tsv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    with open(os.path.join(D, 'name_crosswalk_v48.tsv'), 'w', newline='', encoding='utf-8') as fh:
        fh.write('\t'.join(['genome', 'family_v48', 'confident_bp_v48', 'status', 'family_v49', 'v49_families']) + '\n')
    print(f'{G}: {why}; {len(rows)} families keep the names of this run')
    return {r['family'] for r in fams}


def is_complex(G, f): return re.fullmatch(fr'{G}Sat\d+', f or '') is not None


def class_match(G, prev, new, root):
    """v4.8 class key -> list of v4.9 class keys (see the docstring, step 1); also returns the kind of match"""
    s8 = {(r['array_id'], r['monomer_class']): r['sequence'] for r in rd(os.path.join(prev, G, 'support.tsv'))}
    s9 = {(r['array_id'], r['monomer_class']): r['sequence'] for r in rd(os.path.join(new, G, 'support.tsv'))}
    by_arr = collections.defaultdict(list)
    for k in s9: by_arr[k[0]].append(k)
    red = collections.defaultdict(list)
    try: dirs = (sc5.out_dir(G, root.replace(chr(92), '/')), sc5.new_dir(G, root.replace(chr(92), '/')))      # 2026-11-29: prefix from the genome config
    except KeyError: dirs = (os.path.join(root, 'out', f'fClaHyb_{G}_satellites'), os.path.join(root, f'new03_{G}'))
    for d in dirs:
        for r in rd(os.path.join(d, '03_unit_reduction.tsv')):
            if r.get('decision') == 'applied':
                for t in r['subunit_classes'].split(','):
                    t = t.split('>')[-1].strip()
                    if t: red[(r['array_id'], r['parent_class'])].append((r['array_id'], t))
    return s8, s9, by_arr, red


def run(G, a, hand_map):
    D = os.path.join(a.defs, G); src = os.path.join(D, 'prerename')
    if not a.prev or not os.path.exists(os.path.join(a.prev, G, 'classes_families.tsv')):
        return no_previous(G, a, D, 'no older definitions given: names of this run kept' if not a.prev else f'older definitions not found for {G} ({a.prev}): names of this run kept')
    if not os.path.isdir(src):                                   # keep the tables of denovo_final.py once; reruns start from them
        os.makedirs(src)
        for f in os.listdir(D):
            if os.path.isfile(os.path.join(D, f)) and (f.endswith('.tsv') or f.endswith('.fa') or f == 'summary.txt') and not f.startswith('name_crosswalk'):
                shutil.copy2(os.path.join(D, f), os.path.join(src, f))
    cf8 = [r for r in rd(os.path.join(a.prev, G, 'classes_families.tsv')) if r['family'] != 'unsupported']
    cf9 = rd(os.path.join(src, 'classes_families.tsv')); fam9 = {(r['array_id'], r['monomer_class']): r['family'] for r in cf9}
    gb9 = {(r['array_id'], r['monomer_class']): int(r['good_bp']) for r in cf9}; kind9 = {(r['array_id'], r['monomer_class']): r['kind'] for r in cf9}
    fams9 = rd(os.path.join(src, 'families.tsv')); fams8 = {r['family']: r for r in rd(os.path.join(a.prev, G, 'families.tsv'))}
    s8, s9, by_arr, red = class_match(G, a.prev, a.defs, a.root)
    W = collections.defaultdict(collections.Counter); kinds = collections.Counter(); bp8 = collections.Counter()
    BYSEQ = getattr(a, 'match', 'sequence') == 'sequence'
    idx = seq_index(s9, {c for c in s9 if fam9.get(c, 'unsupported') != 'unsupported'}) if BYSEQ else None
    for r in cf8:
        k = (r['array_id'], r['monomer_class']); f8 = r['family']; q = s8.get(k, ''); bp8[f8] += int(r['good_bp']); tg = []
        if BYSEQ:      # the older class is looked for by its SEQUENCE among all classes of this run (array ids of two runs are unrelated numberings)
            cs = seq_candidates(q, idx) if q else []
            cand = [(circ_id(q, s9[c]), gb9.get(c, 0), c) for c in cs if 0.8 <= len(s9[c]) / max(1, len(q)) <= 1.25]; cand = [x for x in cand if x[0] >= MATCH_ID]
            if cand: tg = [max(cand)[2]]; kinds['same sequence'] += 1
            else:
                sd = []
                for c in cs:
                    kk = round(len(q) / max(1, len(s9[c])))
                    if 2 <= kk <= 6 and abs(kk * len(s9[c]) - len(q)) <= 0.1 * len(q):
                        v = circ_id(q, s9[c])
                        if v >= MATCH_ID: sd.append((v, gb9.get(c, 0), c))
                if sd: tg = [max(sd)[2]]; kinds['sub-unit of the older class (same sequence)'] += 1
                else: kinds['unmatched'] += 1
        elif k in s9 and circ_id(q, s9[k]) >= MATCH_ID: tg = [k]; kinds['same class'] += 1
        elif red.get(k): tg = red[k]; kinds['reduced to sub-units'] += 1      # 2026-11-20: the split parent goes to its sub-units FIRST
        else:                                                                # (before: a leftover 686-bp class of the same parent was taken)
            cand = [(circ_id(q, s9[c]), c) for c in by_arr.get(k[0], []) if q and 0.8 <= len(s9[c]) / max(1, len(q)) <= 1.25 and fam9.get(c, 'unsupported') != 'unsupported']
            cand = [x for x in cand if x[0] >= MATCH_ID]
            if cand: tg = [max(cand)[1]]; kinds['other class, same sequence'] += 1
            else:
                sd = []
                for c in by_arr.get(k[0], []):
                    if kind9.get(c) != 'D' or fam9.get(c, 'unsupported') == 'unsupported' or not q: continue
                    kk = round(len(q) / max(1, len(s9[c])))
                    if 2 <= kk <= 6 and abs(kk * len(s9[c]) - len(q)) <= 0.1 * len(q):
                        v = circ_id(q, s9[c])
                        if v >= MATCH_ID: sd.append((v, c))
                if sd: tg = [max(sd)[1]]; kinds['seed sub-unit of the class'] += 1
                else: kinds['unmatched'] += 1
        for t in {t for t in tg if t in fam9}: W[fam9[t]][f8] += gb9.get(t, 0) or 1
    best8 = {f9: c.most_common(1)[0][0] for f9, c in W.items() if c}
    inv = collections.defaultdict(collections.Counter)
    for f9, c in W.items():
        for f8, w in c.items(): inv[f8][f9] += w
    best9 = {f8: c.most_common(1)[0][0] for f8, c in inv.items()}
    names8 = set(fams8); final = {}; dec = {}; note = {}
    order = sorted(fams9, key=lambda r: -int(r['confident_bp']))
    for r in order:                                              # 1) v4.8 names kept where the partner is reciprocal and not a merge
        f9 = r['family']
        if not is_complex(G, f9) or f9 not in best8: continue
        c = W[f9]; tot = sum(c.values()); top = c.most_common(2); f8 = top[0][0]
        if not is_complex(G, f8): continue
        sh1 = top[0][1] / tot; sh2 = top[1][1] / tot if len(top) > 1 else 0.0
        if best9.get(f8) != f9: dec[f9] = f'not reciprocal (best v4.8 partner {f8} goes to {best9.get(f8)})'; continue
        if sh2 >= MERGE_SHARE: dec[f9] = f'merge of {top[0][0]} ({sh1:.2f}) and {top[1][0]} ({sh2:.2f})'; continue
        if sh1 < MIN_SHARE: dec[f9] = f'best v4.8 partner {f8} gives only {sh1:.2f}'; continue
        final[f9] = f8; dec[f9] = 'v4.8 name kept' if f8 == f9 else f'v4.8 name restored (was {f9})'
        L8 = int(float(fams8[f8].get('rep_length_bp') or 0)); L9 = int(float(r.get('rep_length_bp') or 0))
        if L8 and L9 and L8 >= 1.8 * L9 and abs(L8 / L9 - round(L8 / L9)) <= 0.1 * round(L8 / L9):
            note[f9] = f'{f8}: {round(L8 / L9)}-mer of {L9} bp (v4.8 unit {L8} bp)'
    taken = set(final.values()); nxt = NEW_FROM
    for r in order:                                              # 2) every other family: own name unless it collides; else a new number
        f9 = r['family']
        if f9 in final: continue
        if not is_complex(G, f9): final[f9] = f9; dec.setdefault(f9, 'simple repeat, named by content'); continue
        if f9 not in names8 and f9 not in taken: final[f9] = f9; dec.setdefault(f9, 'new in v4.9 (name not used in v4.8)')
        else:
            while f'{G}Sat{nxt}' in names8 or f'{G}Sat{nxt}' in taken or f'{G}Sat{nxt}' in fam9.values(): nxt += 1
            final[f9] = f'{G}Sat{nxt}'; nxt += 1; dec[f9] = dec.get(f9, 'no v4.8 partner') + f'; new number (was {f9})'
        taken.add(final[f9])
    assert len(set(final.values())) == len(final), 'duplicate final names'
    # ---- rewrite the tables
    tok = re.compile(fr'(?<![A-Za-z0-9_]){G}Sat\d+(?![0-9])')
    def nm(v): return tok.sub(lambda m: final.get(m.group(0), m.group(0)), v)
    for f in sorted(os.listdir(src)):
        p = os.path.join(src, f); o = os.path.join(D, f)
        if f.endswith('.tsv'):
            rows = list(csv.reader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
            if not rows: shutil.copy2(p, o); continue
            h = rows[0]; ix = [i for i, c in enumerate(h) if c in NAMECOLS or c == 'name_source']
            if f == 'families.tsv': h = h + ['v48_name_note']
            with open(o, 'w', newline='', encoding='utf-8') as fh:
                w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(h)
                for r in rows[1:]:
                    old = r[0]
                    for i in ix:
                        if i < len(r): r[i] = nm(r[i])
                    if f == 'families.tsv': r = r + [note.get(old, '')]
                    w.writerow(r)
        elif f.endswith('.fa'):
            with open(o, 'w', newline='\n', encoding='utf-8') as fh:
                for l in open(p, encoding='utf-8'):
                    if l.startswith('>'): t = l[1:].split(' ', 1); l = '>' + nm(t[0].rstrip('\n')) + (' ' + t[1] if len(t) > 1 else '\n')
                    fh.write(l)
        elif f == 'summary.txt':
            shutil.copy2(p, o)
            with open(o, 'a', encoding='utf-8') as fh: fh.write(f'names: stable_names.py (v4.8 names kept where the sequence is the same; see name_crosswalk.tsv); the names above are the pre-rename ones\n')
    rows = []
    for r in order:
        f9 = r['family']; c = W.get(f9, collections.Counter()); tot = sum(c.values())
        rows.append(dict(genome=G, name_before=f9, name_final=final[f9], decision=dec.get(f9, ''), confident_bp=r['confident_bp'], rep_length_bp=r.get('rep_length_bp', ''),
                         v48_partners=';'.join(f'{x}:{v / tot:.2f}' for x, v in c.most_common(4)) if tot else 'none', v48_name_note=note.get(f9, '')))
    with open(os.path.join(D, 'name_crosswalk.tsv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    back = {v: k for k, v in final.items()}; r8 = []
    for f8 in sorted(fams8, key=lambda f: -int(fams8[f]['confident_bp'])):
        c = inv.get(f8, collections.Counter()); tot = sum(c.values()); b9 = best9.get(f8)
        if b9 is not None and b9 not in final: b9 = None      # 2026-11-20: best v4.9 partner is a non-family label (e.g. 'unsupported' classes): treat as not found
        c = collections.Counter({k: v for k, v in c.items() if k in final}); tot = sum(c.values())
        st = ('kept' if f8 in back else 'not found in v4.9' if not b9 else
              f'merged into {final[b9]}' if dec.get(b9, '').startswith('merge') else
              f'absorbed into {final[b9]} (which keeps that name)' if final[b9] in names8 else f'goes to {final[b9]}')
        if len(c) > 1 and tot and c.most_common(2)[1][1] / tot >= MERGE_SHARE: st += ' (split over several v4.9 families)'
        r8.append(dict(genome=G, family_v48=f8, confident_bp_v48=fams8[f8]['confident_bp'], status=st, family_v49=final.get(b9, 'none') if b9 else 'none',
                       v49_families=';'.join(f'{final.get(x, x)}:{v / tot:.2f}' for x, v in c.most_common(4)) if tot else 'none'))
        hand_map[(G, f8)] = final.get(b9) if b9 else None
    with open(os.path.join(D, 'name_crosswalk_v48.tsv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(r8[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(r8)
    n = collections.Counter(x['decision'].split(' (')[0].split(';')[-1].strip() for x in rows)
    print(f'{G}: class match {dict(kinds)}'); print(f'{G}: v4.9 families {len(rows)}; decisions {dict(n.most_common(8))}')
    print(f'{G}: v4.8 families {len(r8)}: kept {sum(x["status"] == "kept" for x in r8)}, not found {sum(x["status"] == "not found in v4.9" for x in r8)}')
    for x in rows:
        if x['v48_name_note']: print('  ', x['name_final'], '|', x['v48_name_note'])
    return set(final.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--defs', default=sc5.path('defs_final', '')); ap.add_argument('--prev', default=sc5.path('names_prev', ''))
    ap.add_argument('--root', default=ROOT, help='tree with out/ and new03_<G>/ (03_unit_reduction.tsv)'); ap.add_argument('--tags', default=','.join(sc5.genomes()))
    ap.add_argument('--hand', default=sc5.path('hand_decisions', '')); ap.add_argument('--hand-out', default=os.path.join(ROOT, 'run_inputs', 'hand_decisions_v49.tsv'))
    ap.add_argument('--match', default='sequence', choices=['sequence', 'array'], help='how a class of the older definitions is found in this run: by its sequence among all classes '
                    '(default since 2026-11-29: a de novo run numbers its arrays again) or by array id as before (only valid when both runs share the step-03 arrays)')
    a = ap.parse_args()
    if a.prev and not os.path.isdir(a.prev): print(f'NOTE: older definitions {a.prev} not found: optional, the names of this run are kept', flush=True); a.prev = ''
    print(f'stable_names.py PICKED: definitions {a.defs} | v4.8 definitions {a.prev} | step-03 tree {a.root} | hand decisions {a.hand} -> {a.hand_out}', flush=True)
    hand_map = {}; names = {}
    for G in a.tags.split(','): names[G] = run(G, a, hand_map)
    if a.hand and os.path.exists(a.hand) and a.hand_out:
        rows = rd(a.hand); os.makedirs(os.path.dirname(a.hand_out), exist_ok=True); out = []
        for r in rows:
            G, f = r['haplotype'], r['family']; r = dict(r); r['family_v48'] = f
            if f in names.get(G, set()) and hand_map.get((G, f)) in (f, None): r['mapping'] = 'same name in v4.9'
            elif hand_map.get((G, f)): r['family'] = hand_map[(G, f)]; r['mapping'] = f'mapped through name_crosswalk_v48.tsv ({f} -> {r["family"]})'
            else: r['mapping'] = 'NOT FOUND in v4.9: decision has no family (check by hand)'
            # other v4.8 families whose sequence now sits in this family (e.g. an n-mer absorbed by its monomer family): the decision
            # would apply to them too, so they are listed and printed for a check by hand
            ab = sorted(f8 for (G2, f8), t in hand_map.items() if G2 == G and t == r['family'] and f8 != f)
            r['absorbed_v48_families'] = ';'.join(ab) or 'none'
            out.append(r); print(f"hand decision {G} {f}: {r['mapping']}" + (f'; WARNING: also holds v4.8 families {ab} (check that the decision fits them)' if ab else ''))
        with open(a.hand_out, 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
        print('written', a.hand_out)


if __name__ == '__main__':
    main()
