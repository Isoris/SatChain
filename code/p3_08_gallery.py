"""p3_08_gallery.py (2026-11-17, pattern 3): gallery, one page per composite locus: the unit drawn to scale with its parts, the
satellite track with the junctions, the junction positions, the divergence numbers. Every number on a page is in a table
(locus_forms.tsv, units.tsv, part_occurrences.tsv, modules.tsv, ages_per_locus.tsv, junction_frames.tsv, consensus_profiles.tsv).
Output: gallery_P3_spacer_backbone.pdf (names as selectable text, fonttype 42) and gallery_index.tsv.  usage: p3_08_gallery.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
plt = plt_setup()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
LFall = rd(f'{OUT}/locus_forms.tsv'); OCC = collections.defaultdict(list)
for o in rd(f'{OUT}/part_occurrences.tsv'): OCC[o['locus_form']].append(o)
MOD = rd(f'{OUT}/modules.tsv'); pm = {p: m for m in MOD for p in m['parts'].split(',')}
AG = {r['locus']: r for r in rd(f'{OUT}/ages_per_locus.tsv')}; JF = {r['locus']: r for r in rd(f'{OUT}/junction_frames.tsv')}
units = rd(f'{OUT}/units.tsv'); PROF = collections.defaultdict(list)
for r in rd(f'{OUT}/consensus_profiles.tsv'): PROF[(r['locus'], r['form'])].append((int(r['pos']), float(r['div40'])))
gaps = rd(f'{OUT}/gaps.tsv'); cons = read_fa(f'{OUT}/spacer_consensus.fa')
CLS = {'core': '#1b4f72', 'common': '#2e86c1', 'variable': '#f39c12', 'rare': '#c0392b', 'absent': '#bdbdbd'}
CLS_LAB = {'core': 'core: in >= 90 % of the loci of this genome', 'common': 'common: 50-90 %', 'variable': 'variable: 10-50 %', 'rare': 'rare: < 10 % (this locus only or nearly)', 'absent': 'part found only in forms with < 3 units'}
ANN = {'RTE': ('#6c3483', 'RTE body (earlier consensus, 3,110 bp)'), 'INS': ('#117a65', '6-kb insert (earlier representative)'), 'SAT': ('#d98880', 'satellite-like (03 monomer >= 70 %)'), 'LOW': ('#7f8c8d', 'low complexity >= 30 %'),
       'TE': ('#aeb6bf', 'other sequence of the EDTA entry TE_00003409'), 'NEW': ('#f7dc6f', 'not in these references')}
def ann(m):
    if m['RTE_body']: return 'RTE'
    if m['insert6kb']: return 'INS'
    if m['satellite_like'] == '1': return 'SAT'
    if float(m['low_complexity_share']) >= 0.3: return 'LOW'
    if m['TE_00003409']: return 'TE'
    return 'NEW'
loci = []
for r in LFall:
    if r['locus'] not in loci: loci.append(r['locus'])
IDX = []
with PdfPages(f'{OUT}/gallery_P3_spacer_backbone.pdf') as pdf:
    for pg, a in enumerate(loci):
        forms = [r for r in LFall if r['locus'] == a]; r = forms[0]; G = r['genome']; fid = f"{a}|{r['form']}"; gg = [g for g in gaps if g['locus'] == a]
        fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.02, 0.965, f"{a}   {r['chrom']}   {r['dominant_family']}  subfamily {r['subfamily'] or 'na'}   class {r['locus_class']}   candidate centromere array: {'yes' if r['candidate_centromere_array'] == '1' else 'no'}", fontsize=11, fontweight='bold')
        k = collections.Counter(g['kind'] for g in gg); fig.text(0.02, 0.945, f"blocks {len(gg) + 1}; gaps between blocks: " + ', '.join(f'{v} {kk}' for kk, v in k.items()) + f"; length forms {len(forms)}; page shows form {r['form']} ({r['n_units']} units, flanks {r['flank_strands']})", fontsize=7.5)
        ok = r['status'] == 'ok' and fid in cons
        # A: unit to scale
        ax = fig.add_axes([0.05, 0.73, 0.92, 0.17]); ax.set_ylim(-1.6, 3.3); ax.set_yticks([]); ax.spines['left'].set_visible(False)
        if ok:
            L = len(cons[fid]); dl = int(r['dm_left_bp'] or 0); dr = int(r['dm_right_bp'] or 0); fl = 0.06 * L + 300
            ax.add_patch(Rectangle((-dl - fl, 1.0), fl, 0.8, color='#148f77')); ax.add_patch(Rectangle((L + dr, 1.0), fl, 0.8, color='#148f77'))
            if dl: ax.add_patch(Rectangle((-dl, 1.0), dl, 0.8, color='#a2d9ce'))
            if dr: ax.add_patch(Rectangle((L, 1.0), dr, 0.8, color='#a2d9ce'))
            ax.add_patch(Rectangle((0, 1.0), L, 0.8, facecolor='white', edgecolor='#444444', lw=0.5))
            last = ''
            for o in sorted(OCC[fid], key=lambda o: int(o['q_start'])):
                m = pm[o['part']]; qs, qe = int(o['q_start']), int(o['q_end']); c = CLS[m[f'class_{G}']]
                ax.add_patch(Rectangle((qs, 1.0), qe - qs, 0.8, facecolor=c, edgecolor='white', lw=0.2)); ax.add_patch(Rectangle((qs, 0.25), qe - qs, 0.45, facecolor=ANN[ann(m)][0], edgecolor='white', lw=0.2))
                lab = m['module'] + o['strand']
                if lab != last: ax.text(qs, 1.9 + 0.33 * (len(ax.texts) % 3), lab, fontsize=3.6, rotation=0, ha='left', va='bottom')
                last = lab
            ax.set_xlim(-dl - fl - 50, L + dr + fl + 50); ax.text(-dl - fl, 0.0, 'satellite\n(array)', fontsize=5, va='top'); ax.text(L + dr, 0.0, 'satellite\n(array)', fontsize=5, va='top')
            ax.text(0, -0.55, f"stop: monomer position {r['stop'] or r['left_phase']} (common frame {r['stop_master'] or r['left_phase_master']})", fontsize=6, ha='left', va='top', color='#8E2C48')
            ax.text(L, -0.55, f"resume: position {r['resume'] or r['right_phase']} (common frame {r['resume_master'] or r['right_phase_master']})", fontsize=6, ha='right', va='top', color='#2C6E9B')
            ax.set_xlabel('X AXIS = POSITION IN THE SPACER CONSENSUS (bp; 0 = first non-satellite base), unit orientation = satellite on the + strand of the common frame', fontsize=6.5, fontweight='bold')
            ax.set_title('UNIT TO SCALE. Upper bar = parts coloured by how many loci of the genome carry the module; lower bar = what the part is in the earlier references; labels = module and orientation', fontsize=7, loc='left')
        else: ax.text(0.5, 0.5, f"junctions not read for this form ({r['status']})", transform=ax.transAxes, ha='center')
        h = [Rectangle((0, 0), 1, 1, color=CLS[c]) for c in ('core', 'common', 'variable', 'rare', 'absent')] + [Rectangle((0, 0), 1, 1, facecolor='white', edgecolor='#444444')] + [Rectangle((0, 0), 1, 1, color=v[0]) for v in ANN.values()] + [Rectangle((0, 0), 1, 1, color='#148f77'), Rectangle((0, 0), 1, 1, color='#a2d9ce')]
        fig.legend(h, [CLS_LAB[c] for c in ('core', 'common', 'variable', 'rare', 'absent')] + ['white: no part placed'] + [v[1] for v in ANN.values()] + ['satellite array', 'degenerate monomers (between array end and end of homology)'], loc='upper left', bbox_to_anchor=(0.05, 0.665), ncol=5, fontsize=5.5, frameon=False)
        # B: satellite track
        ax2 = fig.add_axes([0.05, 0.42, 0.92, 0.15]); pr = sorted(PROF[(a, r['form'])])
        if pr and ok:
            hl = int(r['cons_hom_left']); x = np.array([p for p, _ in pr]) - hl + 20; y = np.array([d for _, d in pr]); ax2.fill_between(x, 0, y, color='#566573', lw=0, label='divergence of a 40-bp window from the tiled monomer of the locus')
            ax2.axhline(0.42, color='#b03a2e', lw=0.5, ls=':', label='level of unrelated DNA (~0.42)')
            for v, c, lab in ((0, '#8E2C48', 'end of satellite homology, left (stop)'), (int(r['cons_hom_right']) - hl, '#2C6E9B', 'end of satellite homology, right (resume)'), (int(r['cons_arr_left']) - hl, '#148f77', 'array end, left and right'), (int(r['cons_arr_right']) - hl, '#148f77', None)):
                ax2.axvline(v, color=c, lw=0.8, label=lab)
            ax2.set_ylim(0, 0.6); ax2.set_xlim(x.min(), x.max()); ax2.legend(frameon=False, fontsize=5.5, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.28))
        ax2.set_ylabel('Y = DIVERGENCE\nFROM THE MONOMER', fontsize=6, fontweight='bold'); ax2.set_xlabel('X AXIS = POSITION IN THE EXTENDED CONSENSUS (bp; same zero as above; 1,350 bp of satellite kept on each side)', fontsize=6.5, fontweight='bold')
        # C: text
        us = [u for u in units if u['locus'] == a and u['form'] == r['form'] and u['status'] == 'ok']; t = []
        if ok:
            t.append(f"JUNCTION (form {r['form']}, ruler = monomer of the locus, {r['ruler_bp']} bp, family {r['ruler_family']}): satellite stops after position {r['stop'] or r['left_phase']}, resumes at {r['resume'] or r['right_phase']}; "
                     f"missing = {r['missing'] if r['missing'] != '' else 'na'} bp (0 = one monomer restored; + absent, - on both sides); common frame {r['stop_master'] or r['left_phase_master']} / {r['resume_master'] or r['right_phase_master']}")
            t.append(f"   left:  ...{r['sat_before'][-40:]} | {r['spacer_first40']}...        right: ...{r['spacer_last40']} | {r['sat_after'][:40]}...")
            t.append(f"   degenerate monomers: left {r['dm_left_bp']} bp (divergence {r['dm_left_div'] or 'na'}), right {r['dm_right_bp']} bp ({r['dm_right_div'] or 'na'}); array divergence to the ruler: left {r['array_div_left']}, right {r['array_div_right']}; "
                     f"array-end positions {r['array_stop'] or r['left_array_phase']} / {r['array_resume'] or r['right_array_phase']}")
            if us: t.append(f"   units of this form: {len(us)}; same left junction as the consensus in {sum(int(u['left_junction_same']) for u in us)}, same right junction in {sum(int(u['right_junction_same']) for u in us)} (identity >= 0.85 and no indel >= 5 bp within 40 bp)")
        g = AG.get(a)
        if g:
            t.append(f"DIVERGENCE (1 - identity). Spacer copies inside the locus: to consensus {g['spacer_within_to_consensus']}, neighbouring units {g['spacer_within_neighbours']} (n {g['n_pairs_neighbours']}), other pairs {g['spacer_within_others']} (n {g['n_pairs_others']}).")
            t.append(f"   Satellite flanks of the same pairs of units (monomers at the same distance from the spacer): neighbours {g['flank_within_neighbours']}, others {g['flank_within_others']}; consecutive monomers inside the flank {g['monomer_adjacent_in_flank']}.")
            t.append(f"   Against other loci of the genome: spacer (homologous segments) nearest {g['spacer_nearest_locus']}, median {g['spacer_median_locus']} ({g['n_loci_with_shared_spacer']} loci share >= 500 bp); monomer nearest {g['monomer_nearest_locus']}, median {g['monomer_median_locus']}.")
        j = JF.get(a)
        if j and j.get('junction_class'): t.append(f"JUNCTION CLASS across loci (stop and resume within 6 bp in the common frame): {j['junction_class']} with {j['junction_class_size']} loci; first modules {j['first_modules']}; last modules {j['last_modules']}")
        t.append('LENGTH FORMS of this locus (form: units, non-satellite bp, stop / resume / missing, status): ' + '; '.join(f"{x['form']}: {x['n_units']}, {x['nonsat_bp'] or 'na'}, {x['stop'] or '-'} / {x['resume'] or '-'} / {x['missing'] if x['missing'] != '' else '-'}, {x['status']}" for x in forms[:9]) + (' ...' if len(forms) > 9 else ''))
        if ok:
            ms = ' '.join((pm[o['part']]['module'] + o['strand']) for o in sorted(OCC[fid], key=lambda o: int(o['q_start']))); out = []
            for w in ms.split():
                if not out or out[-1] != w: out.append(w)
            s = 'MODULE ORDER: ' + ' '.join(out); t += [s[i:i + 230] for i in range(0, min(len(s), 920), 230)]
        fig.text(0.02, 0.355, '\n'.join(t), fontsize=5.6, va='top', family='DejaVu Sans Mono', linespacing=1.5)
        fig.text(0.99, 0.008, f'pattern 3, page {pg + 1} of {len(loci)}; genome {G}; consensus of the main length form; code/p3_08_gallery.py, 2026-11-17; tables in patterns_2026-11-17/P3_spacer_backbone/', fontsize=5, color='#555555', ha='right')
        pdf.savefig(fig); plt.close(fig); IDX.append(dict(page=pg + 1, genome=G, locus=a, chrom=r['chrom'], subfamily=r['subfamily'], form=r['form'], status=r['status']))
wr(f'{OUT}/gallery_index.tsv', IDX); print('pages', len(IDX))
