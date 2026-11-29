#!/usr/bin/env python3
"""nonb_examples.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 2 point 4 and section 4 nonB_examples/): OPT-IN figures for
SELECTED junction windows. A figure is an interpretation aid: it DESCRIBES where the predicted motifs of each track lie on one local
sequence. CLAIM TIER written on every figure: DESCRIPTIVE DISPLAY OF PREDICTED SEQUENCE MOTIFS (predicted, not confirmed). It is not
evidence of folding, and no parameter may be tuned on how a figure looks (decision PR4: a change = a new parameter-set version with
its own controls). The machine-readable tracks of EVERY representative are in the tables; figures exist only for chosen cases.

Each figure (PNG and SVG, one window): genomic coordinates on the axis, the boundary and the features on both sides, one row per
track with its candidates as bars (tracks side by side, never merged; boundary-crossing candidates outlined), the local sequence
when the window is short enough to read, the context (junction type, entity, promotion state, clipping), the ALTERNATIVE HYPOTHESES
(every other track with a candidate on the same bases, each with the caveat of its class) and the caption `predicted, not confirmed`.
usage: nonb_examples.py [--nonb DIR] [--junction-ids ID ...] [--auto N]      (--auto N = the first N windows, by id, that hold a boundary-crossing candidate)"""
import argparse, collections, os, sys, textwrap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, nonb_common as NB

CLAIM = 'claim tier: DESCRIPTIVE display of PREDICTED sequence motifs (predicted, not confirmed; not evidence of a formed structure)'
CLASS_COLOUR = {'G_quadruplex': '#1b6ca8', 'i_motif_compatible_C_rich': '#6aaed6', 'Z_DNA': '#c0392b', 'hairpin_stem_loop': '#1e8449', 'cruciform': '#7dcea0', 'triplex_H_DNA': '#8e44ad', 'slipped_strand': '#b9770e'}


def draw(path_base, win, cands, cov):
    """one window: win = the window row, cands = its candidate rows, cov = its coverage rows (one per track)"""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    lo, hi = int(win['window_start0']), int(win['window_end0']); n = hi - lo; b = str(win['boundary0']); b0 = int(b.split('-')[0]); b1 = int(b.split('-')[-1]); tracks = [r['track'] for r in cov]
    fig = plt.figure(figsize=(10, 2.6 + 0.32 * len(tracks) + 2.2)); ax = fig.add_axes([0.52, 0.42, 0.45, 0.44]); by = collections.defaultdict(list)
    for r in cands: by[r['track']].append(r)
    nf = 0
    for i, t in enumerate(tracks):
        y = len(tracks) - 1 - i; cls = cov[i]['candidate_class']
        fails = cov[i].get('method_validation') == 'FAILED_VALIDATION'; nf += fails
        ax.text(lo - 0.01 * n, y, f'{t}  [{cls.replace("_", " ")}]' + (f'  ({NB.FAILS_TEXT})' if fails else '  (control cells not run)' if cov[i].get('method_validation') not in ('VALIDATED', 'FAILED_VALIDATION') else ''), ha='right', va='center', fontsize=8, color='black' if cov[i]['status'] != 'NOT_TESTED' else '#999999')
        if cov[i]['status'] == 'NOT_TESTED': ax.text(lo + 0.01 * n, y, 'not tested: ' + cov[i]['status_reason'][:70], fontsize=6.5, va='center', color='#999999'); continue
        if t == 'IR_dyad_density': ax.text(lo + 0.01 * n, y, 'per-sequence measure (no interval; value in the predictions table)', fontsize=6.5, va='center', color='#666666')
        for r in by.get(t, []):
            s, e = int(r['candidate_genome_start0']), int(r['candidate_genome_end0']); cross = r['crosses_boundary'] == 'true'
            ax.barh(y, e - s, left=s, height=0.62, color=CLASS_COLOUR.get(cls, '#777777') if not fails else 'white', edgecolor='black' if cross else CLASS_COLOUR.get(cls, '#777777') if fails else 'none', linewidth=1.4 if cross else 0.9 if fails else 0, alpha=0.85, hatch='////' if fails else None)
    ax.axvspan(b0, max(b1, b0 + 0.001 * n), color='#f1c40f', alpha=0.5, lw=0); ax.axvline(b0, color='black', lw=0.8, ls='--')
    ax.text(b0, len(tracks) - 0.3, ' boundary', fontsize=8, va='bottom'); ax.set_xlim(lo, hi); ax.set_ylim(-0.7, len(tracks) + 0.2); ax.set_yticks([]); ax.set_xlabel(f"{win['chrom']} position (bp, 0-based), genome {win['genome']}", fontsize=9)
    ax.tick_params(labelsize=8)
    for sp in ('top', 'right', 'left'): ax.spines[sp].set_visible(False)
    fig.text(0.02, 0.975, f"Predicted non-B sequence motifs at one {win['junction_type'].replace('_', ' ')} junction (one row per track, colour = class named in brackets)", fontsize=10, weight='bold', va='top')
    fig.text(0.02, 0.95, CLAIM, fontsize=8.5, va='top')
    fig.text(0.02, 0.925, f"left: {win['left_feature_id'][:60]}   |   right: {win['right_feature_id'][:60]}", fontsize=7.5, va='top')
    ctx = (f"Context: entity {win['entity_id']} ({win['entity_type']}; E-library promotion state: {win.get('promotion_state') or 'n/a'}); window {win['chrom']}:{lo}-{hi}, flanks {win['left_flank_bp']} / {win['right_flank_bp']} bp"
           f" (requested {win['requested_flank_bp']}; clipping: {win.get('clip_reason') or 'none'}); parameter set {win['parameter_set']}; bars outlined in black cross the boundary (junction-spanning; their bases are counted once). HATCHED, unfilled bars = tracks whose {NB.FAILS_TEXT} on fixtures ({nf} of {len(tracks)} here): recorded, never a finding; filled bars = tracks that pass their fixture cells (reference check outstanding).")
    seq = win.get('window_sequence', ''); stxt = 'Local sequence (+ strand): ' + (seq if len(seq) <= 220 else seq[:100] + ' ... ' + seq[-100:] + f' ({len(seq)} nt; full sequence in the junction table)')
    classes = sorted({r['candidate_class'] for r in cands}); alt = 'Alternative hypotheses on these bases (each a predicted motif of its own rule, none confirmed): ' + ('; '.join(f"{c.replace('_', ' ')} [{NB.CLASS_CAVEAT.get(c, '')}]" for c in classes) or 'no track has a candidate in this window')
    y = 0.33
    for txt, fs in ((ctx, 7.5), (stxt, 6.5), (alt, 7.2), (f'Caption: {NB.CAPTION}. A sequence motif compatible with a class is a prediction from the sequence by a published rule; it does not show that the DNA adopts the structure. Tracks are side by side and not combined.', 7.5)):
        wrapped = textwrap.fill(txt, 150 if fs > 7 else 170); fig.text(0.02, y, wrapped, fontsize=fs, va='top', family='monospace' if txt is stxt else None); y -= 0.022 * (wrapped.count('\n') + 1) + 0.012
    for ext in ('png', 'svg'): fig.savefig(f'{path_base}.{ext}', dpi=450 if ext == 'png' else None)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--nonb', default=''); ap.add_argument('--junction-ids', nargs='*', default=[]); ap.add_argument('--auto', type=int, default=0); ap.add_argument('--out', default='')
    a = ap.parse_args()
    if not a.nonb:
        import sc5; a.nonb = f'{sc5.run_root()}/epath/nonb'
    jp = os.path.join(a.nonb, 'E_module_nonB_junction_candidates.tsv')
    if not os.path.exists(jp): sys.exit(f'!! nonb_examples: {jp} is absent (stage nonb_scan): no figure')
    rows = LC.rd(jp); byj = collections.defaultdict(lambda: dict(window=None, cand=[], cov=[]))
    for r in rows:
        d = byj[r['junction_id']]
        if r['row_type'] == 'window': d['window'] = r
        elif r['row_type'] == 'candidate': d['cand'].append(r)
        elif r['row_type'] == 'coverage' and r['track'] != 'ALL': d['cov'].append(r)
    ids = list(a.junction_ids)
    if a.auto: ids += [j for j in sorted(byj) if j not in ids and any(c['crosses_boundary'] == 'true' for c in byj[j]['cand'])][:a.auto]
    OUT = a.out or os.path.join(a.nonb, 'nonb_examples'); os.makedirs(OUT, exist_ok=True); man = []
    for j in ids:
        d = byj.get(j)
        if not d or not d['window']: man.append(dict(junction_id=j, file='', status='NOT_TESTED', note='junction id not found or window not scanned')); continue
        base = os.path.join(OUT, 'nonB_example_' + ''.join(ch if ch.isalnum() else '_' for ch in j)); draw(base, d['window'], d['cand'], d['cov'])
        man.append(dict(junction_id=j, file=os.path.basename(base) + '.png', status='drawn', note=f"{len(d['cand'])} candidates in {len({c['track'] for c in d['cand']})} tracks; {sum(1 for c in d['cand'] if c['crosses_boundary'] == 'true')} cross the boundary", claim_tier=CLAIM, caption=NB.CAPTION))
    LC.wr(os.path.join(OUT, 'nonB_examples_manifest.tsv'), ['junction_id', 'file', 'status', 'note', 'claim_tier', 'caption'], man, [CLAIM, 'opt-in figures for selected windows; selection: ' + ('ids given by the caller' if a.junction_ids else '') + (f' first {a.auto} windows (by id) with a boundary-crossing candidate' if a.auto else '')])
    print(f'-> {OUT}: {sum(1 for m in man if m["status"] == "drawn")} figures (PNG + SVG), manifest nonB_examples_manifest.tsv', flush=True)


if __name__ == '__main__':
    main()
