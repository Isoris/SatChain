"""junction_phase.py (2026-11-17, exploratory): history of the composite periodic arrays, read at the junctions.
Author: "historical reconstruction of the composite periodic: what block sets came first; subtract; the TE came after, or how does it
work?"  Test: if the spacer entered the satellite ONCE and the whole unit (satellite block + spacer) was then copied, every unit of an
array is cut at the same position of the monomer on both sides of the spacer, and taking the spacer out gives back one intact monomer
(perhaps with a few bases duplicated or missing). Independent insertions would give different positions in different units. The same
positions in arrays of different chromosomes = the insertion is older than the spread of the unit to those chromosomes.
Per locus (composite loci of architecture_2026-11-17/loci.tsv, catalogue runs of the chain run): for each pair of consecutive runs of the
dominant family, the satellite side of both junctions is read from the genome: 80 bp inside the run are anchored on the family
representative (both strands), the monomer is tiled from there across the run end, and the junction = the last base before the match
to the tiled monomer falls below 9 of 12. Reported in monomer coordinates and unit orientation (the orientation of the representative):
  left   position (1..L) of the last satellite base before the spacer
  right  position of the first satellite base after the spacer
  missing = (right - left - 1) mod L, folded to (-L/2, L/2]: 0 = removing the spacer restores the monomer exactly; +k = k bases of the
            monomer are absent; -k = k bases are present on both sides (duplicated at the insertion site).
Outputs exploratory_context_2026-11-17/junctions/junctions_<G>.tsv, junction_summary_<G>.tsv, junction_phase_<G>.pdf / .png
usage: junction_phase.py <G> [run folder=run] [classes=P]"""
import sys, os, csv, collections
import numpy as np, edlib
csv.field_size_limit(1 << 30)
G = sys.argv[1]; RUN = sys.argv[2] if len(sys.argv) > 2 else 'run'; CL = set((sys.argv[3] if len(sys.argv) > 3 else 'P').split(','))
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/exploratory_context_2026-11-17/junctions'; os.makedirs(OUT, exist_ok=True)
FA = f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'; D = f'{R}/denovo_final_2026-11-17/{G}'
COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]
class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {}
        for l in open(p + '.fai'):
            n, ln, off, lb, lby = l.split('\t')[:5]; self.idx[n] = (int(ln), int(off), int(lb), int(lby))
    def get(self, c, a, b):
        ln, off, lb, lby = self.idx[c]; a = max(0, a); b = min(ln, b); s0 = off + (a // lb) * lby + a % lb; s1 = off + (b // lb) * lby + b % lb
        self.fh.seek(s0); return self.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode().upper()
fx = Fasta(FA)
reps = {}
for l in open(f'{D}/family_representatives.fa'):
    l = l.strip()
    if l.startswith('>'): n = l[1:].split()[0]; reps[n] = ''
    elif l: reps[n] += l.upper()
local = {}; best_bp = collections.Counter(); sup = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='	')}
for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='	'):
    if r['family'] != 'unsupported' and int(r['good_bp']) > best_bp[r['array_id']] and r['sequence_type'] == 'complex': best_bp[r['array_id']] = int(r['good_bp']); local[r['array_id']] = sup[r['array_id'] + '|' + r['monomer_class']]
loci = [r for r in csv.DictReader(open(f'{R}/architecture_2026-11-17/loci.tsv'), delimiter='\t') if r['genome'] == G and r['arch_class'] in CL]
runs = collections.defaultdict(list)
for r in csv.DictReader(open(f'{R}/{RUN}/cat59/59_catalogue_{G}.tsv'), delimiter='\t'): runs[r['array_id']].append((int(r['start0']), int(r['end']), r['family'], r['chrom']))
def edge(seq, rep):
    """seq: 80 bp inside the run then up to 100 bp beyond its end, read in the direction leaving the run. Returns (unit position of
    the last satellite base, 1-based; orientation +1 / -1 of the representative relative to seq) or None."""
    L = len(rep); best = None
    for o, t in ((1, rep), (-1, rc(rep))):
        a = edlib.align(seq[:80], t + t + t, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], o, t, a['locations'][0][0] % L)
    if best is None or best[0] > 16: return None
    _, o, t, p0 = best; E = (t * (len(seq) // L + 3))[p0:p0 + len(seq)]; m = np.array([a == b for a, b in zip(seq, E)]); last = 79
    for i in range(80, len(seq)):
        w = m[max(0, i - 11):i + 1]
        if w.sum() >= 9 and m[i]: last = i
        elif i - last > 12: break
    q = (p0 + last) % L                                   # index in t of the last satellite base
    return ((q + 1) if o == 1 else (L - q)), o            # position in the representative, 1-based
J = []; S = []
for lc in loci:
    a = lc['locus_id']; dom = lc['dominant_family']
    if dom not in reps: continue
    # 2026-11-17: the family representative is too far from some arrays (MacSat03 arrays are ~77 % identical to it), so the ruler of a
    # locus = its own most abundant class consensus, rotated and oriented onto the family representative (positions are then in the
    # representative's frame up to a few bp of indels).
    loc = local.get(a); rep = reps[dom]
    if loc:
        best = None
        for t in (loc, rc(loc)):
            al = edlib.align(rep[:min(len(rep), len(t))], t + t, mode='HW', task='locations')
            if al['editDistance'] >= 0 and (best is None or al['editDistance'] < best[0]): best = (al['editDistance'], t, al['locations'][0][0] % len(t))
        if best: rep = best[1][best[2]:] + best[1][:best[2]]
    L = len(rep); rr = sorted(x for x in runs.get(a, []) if x[2] == dom)
    if len(rr) < 4: continue
    c = rr[0][3]; n0 = len(J)
    for (s1, e1, _, _), (s2, e2, _, _) in zip(rr, rr[1:]):
        gap = s2 - e1
        if gap < 500 or e1 - s1 < 300 or e2 - s2 < 300: continue
        lf = edge(fx.get(c, e1 - 80, e1 + 100), rep); rg = edge(rc(fx.get(c, s2 - 100, s2 + 80)), rep)      # right side read leaving run 2 backwards
        if lf is None or rg is None: continue
        (pl, ol), (pr, orr) = lf, rg
        if ol != -orr: continue                            # both sides must be the same strand of the genome
        # in unit orientation: which side is upstream of the spacer
        up, dn = (pl, pr) if ol == 1 else (pr, pl); miss = (dn - up - 1) % L
        if miss > L / 2: miss -= L
        J.append(dict(genome=G, locus=a, chrom=c, family=dom, subfamily=lc.get('variant1', ''), unit_bp=L, junction_left_end0=e1, junction_right_start0=s2, spacer_bp=gap, satellite_strand='+' if ol == 1 else '-',
                      last_position_before_spacer=up, first_position_after_spacer=dn, missing_bases=miss))
    x = J[n0:]
    if len(x) < 3: continue
    cu = collections.Counter(j['last_position_before_spacer'] for j in x); cd = collections.Counter(j['first_position_after_spacer'] for j in x); cp = collections.Counter((j['last_position_before_spacer'], j['first_position_after_spacer']) for j in x)
    (mu, nu), (md, nd), (mp, npair) = cu.most_common(1)[0], cd.most_common(1)[0], cp.most_common(1)[0]; near = sum(1 for j in x if abs(j['last_position_before_spacer'] - mu) <= 2 and abs(j['first_position_after_spacer'] - md) <= 2)
    S.append(dict(genome=G, locus=a, chrom=c, family=dom, subfamily=lc.get('variant1', ''), candidate_centromere_array=lc.get('candidate_centromere_array', ''), junctions=len(x), modal_last_position_before_spacer=mu, share_at_it=round(nu / len(x), 2),
                  modal_first_position_after_spacer=md, share_at_it_2=round(nd / len(x), 2), share_both_within_2bp=round(near / len(x), 2), modal_missing_bases=collections.Counter(j['missing_bases'] for j in x).most_common(1)[0][0],
                  median_spacer_bp=int(np.median([j['spacer_bp'] for j in x]))))
    r_ = S[-1]; print(f"{a} {c[-4:]} {dom} {r_['subfamily'].split('.')[-1]:>3s} {len(x):3d} junctions: spacer after position {mu} ({r_['share_at_it']:.0%}), satellite resumes at {md} ({r_['share_at_it_2']:.0%}); both within 2 bp {r_['share_both_within_2bp']:.0%}; missing {r_['modal_missing_bases']} bp", flush=True)
def wr(p, rows):
    with open(p, 'w', newline='\n') as fh:
        if rows: fh.write('\t'.join(rows[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in rows]
wr(f'{OUT}/junctions_{G}.tsv', J); wr(f'{OUT}/junction_summary_{G}.tsv', S)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
fams = [f for f, _ in collections.Counter(s['family'] for s in S).most_common(3)]
fig, ax = plt.subplots(1, max(1, len(fams)), figsize=(4.2 * max(1, len(fams)), 0.20 * len(S) + 2.2), squeeze=False)
for q, f in enumerate(fams):
    A = ax[0, q]; ss = sorted([s for s in S if s['family'] == f], key=lambda s: (s['subfamily'], s['chrom'])); L = len(reps[f])
    for y, s in enumerate(ss):
        x = [j for j in J if j['locus'] == s['locus']]
        A.scatter([j['last_position_before_spacer'] for j in x], [y - 0.15] * len(x), s=10, color='#8E2C48', alpha=0.5, lw=0); A.scatter([j['first_position_after_spacer'] for j in x], [y + 0.15] * len(x), s=10, color='#2C6E9B', alpha=0.5, lw=0)
    A.set_yticks(range(len(ss))); A.set_yticklabels([f"{s['chrom'][-4:]} {s['subfamily'].split('.')[-1]} (n {s['junctions']})" for s in ss], fontsize=6); A.set_xlim(0, L + 1); A.invert_yaxis()
    A.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (1 to {L})', fontsize=7.5, fontweight='bold'); A.set_title(f'{f}: where the satellite stops and resumes around each spacer', loc='left', fontsize=8, fontweight='bold')
from matplotlib.lines import Line2D
ax[0, 0].legend(handles=[Line2D([], [], marker='o', ls='', color='#8E2C48', label='last satellite base before the spacer'), Line2D([], [], marker='o', ls='', color='#2C6E9B', label='first satellite base after the spacer')], frameon=False, fontsize=6.5, loc='lower right')
fig.text(0.99, 0.004, f'{G}; one dot = one junction; rows = arrays (chromosome, subfamily); runs of {RUN}; code/junction_phase.py, 2026-11-17', fontsize=5, color='#555555', ha='right')
fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(f'{OUT}/junction_phase_{G}.pdf'); fig.savefig(f'{OUT}/junction_phase_{G}.png', dpi=450)
allu = collections.Counter((s['family'], s['modal_last_position_before_spacer'], s['modal_first_position_after_spacer']) for s in S)
print('arrays by (family, position before spacer, position after):', ', '.join(f'{k}: {v}' for k, v in allu.most_common(8)))
