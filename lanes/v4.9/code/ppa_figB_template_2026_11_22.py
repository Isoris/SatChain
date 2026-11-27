#!/usr/bin/env python3
"""ppa_figB_template_2026_11_22.py (pre-production audit G3 follow-up, 2026-11-22): TEMPLATE for Figure B = expected vs measured recovery
of the step-03 discrepancies (Mb, per species) after the production rerun (v4.9b). Read-only.
EXPECTED: from RECONCILIATION.tsv (2026-11-21 audit): per piece with a step03_* origin, mini + satellite stretches, the bp labelled
  fixed_expected (and, as a lighter bar, partly_expected) by the frozen step 03 + step-56 evidence continuity.
MEASURED (only when --v49b is given): the same step03_* pieces covered by runs of the v4.9b catalogue
  (<v49b>/59_catalogue_<G>.tsv, columns chrom, start0, end); measured = covered bp of all step-03 pieces, split by the expected label,
  so that unexpected recoveries and missed expectations both show. Without --v49b the measured bars are drawn as an empty outline
  marked 'pending v4.9b'.
usage: python -E -P ppa_figB_template_2026_11_22.py [--v49b <folder holding 59_catalogue_Gar.tsv / 59_catalogue_Mac.tsv>] [--out <png>]"""
import sys, os, csv, argparse, collections, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppa_arch_features as F
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
csv.field_size_limit(1 << 30)
A = F.V + '/run/preproduction_audit_2026-11-21/architecture'


def pieces():
    out = []
    for r in csv.DictReader((l for l in open(A + '/RECONCILIATION.tsv') if not l.startswith('#') and l.strip()), delimiter='\t'):
        if r['type'] == 'run_without_support' or r['unit_class'] not in ('mini_10-99', 'satellite_100plus'): continue
        if r['pieces_txt']:
            for p in r['pieces_txt'].split('|'):
                m = re.match(r'(\d+)-(\d+) (\S+) (\S+)$', p)
                if m and m.group(3).startswith('step03'): out.append((r['genome'], r['chrom'], int(m.group(1)), int(m.group(2)), m.group(4)))
        elif r['origin'].startswith('step03'):           # missing stretch diagnosed whole (pieces_txt truncated or empty)
            out.append((r['genome'], r['chrom'], int(r['start0']), int(r['end']), r['expected_frozen']))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--v49b', default=None); ap.add_argument('--out', default=A + '/FIG_B_step03_recovery_2026-11-22.png')
    a = ap.parse_args(); P = pieces()
    exp = collections.Counter(); tot = collections.Counter(); meas = collections.Counter()
    for G, c, s, e, ex in P: tot[G] += e - s; exp[(G, ex)] += e - s
    if a.v49b:
        for G in ('Gar', 'Mac'):
            iv = F.Iv()
            for r in csv.DictReader(open(os.path.join(a.v49b, '59_catalogue_%s.tsv' % G)), delimiter='\t'): iv.add(r['chrom'], int(r['start0']), int(r['end']))
            iv.done()
            for g, c, s, e, ex in P:
                if g == G: meas[(G, ex)] += F.ovbp(iv.q(c, s, e), s, e)
    plt = plot.setup(); plt.rcParams.update({'font.size': 10})
    from matplotlib.patches import Patch
    fig, ax = plt.subplots(figsize=(10, 6.5)); y = 0; yt = []
    for G in ('Gar', 'Mac'):
        f, p = exp[(G, 'fixed_expected')] / 1e6, exp[(G, 'partly_expected')] / 1e6
        ax.barh(y, f, color='#2F5597', height=0.6); ax.barh(y, p, left=f, color='#9DB7E0', height=0.6)
        ax.text(f + p, y, '  %.2f Mb expected of %.2f Mb step-03 discrepancy' % (f + p, tot[G] / 1e6), va='center', fontsize=10)
        yt.append((y, r'$\it{%s}$ (%s), expected' % ('C.\\ gariepinus' if G == 'Gar' else 'C.\\ macrocephalus', G)))
        if a.v49b:
            mf = meas[(G, 'fixed_expected')] / 1e6; mo = sum(v for (g, ex), v in meas.items() if g == G and ex != 'fixed_expected') / 1e6
            ax.barh(y + 1, mf, color='#C0392B', height=0.6); ax.barh(y + 1, mo, left=mf, color='#F2B5AE', height=0.6)
            ax.text(mf + mo, y + 1, '  %.2f Mb measured' % (mf + mo), va='center', fontsize=10)
        else:
            ax.barh(y + 1, f + p, color='none', edgecolor='#7F7F7F', hatch='//', height=0.6)
            ax.text(f + p, y + 1, '  pending v4.9b', va='center', fontsize=10, color='#555555')
        yt.append((y + 1, r'$\it{%s}$ (%s), measured' % ('C.\\ gariepinus' if G == 'Gar' else 'C.\\ macrocephalus', G))); y += 2.6
    ax.set_yticks([t[0] for t in yt]); ax.set_yticklabels([t[1] for t in yt], fontsize=10); ax.invert_yaxis(); ax.tick_params(labelsize=10)
    ax.set_xlabel('step-03 discrepancy recovered (Mb; mini + satellite detector stretches)', fontsize=11)
    ax.set_xlim(0, max(tot.values()) / 1e6 * 1.35); ax.set_title('Recovery of step-03 losses: expected vs measured', fontsize=12)
    h = [Patch(color='#2F5597', label='expected fixed (seed / evidence rule)'), Patch(color='#9DB7E0', label='expected partly fixed'),
         Patch(color='#C0392B', label='measured, where a fix was expected'), Patch(color='#F2B5AE', label='measured, not expected'),
         Patch(facecolor='none', edgecolor='#7F7F7F', hatch='//', label='measured: pending v4.9b catalogue')]
    fig.legend(handles=h, loc='lower center', ncol=2, fontsize=9, frameon=False)
    fig.suptitle('Figure B: step-03 recovery after the production rerun', fontsize=14)
    fig.tight_layout(rect=(0, 0.14, 1, 0.95)); fig.savefig(a.out, dpi=plot.DPI); fig.savefig(a.out[:-4] + '.pdf'); plt.close(fig)
    print('written', a.out, dict(exp), flush=True)


if __name__ == '__main__': main()
