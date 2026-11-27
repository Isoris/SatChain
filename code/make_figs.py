#!/usr/bin/env python3
"""make_figs.py: web copies of the representative transition / association graphs for the map page (read-only on all sources), plus one
new plot of the stage-F second-order test from run/cat53/o2/53b_o2_runs.tsv. Writes <lane>/figs/*.png and figs_data.js.
usage: python make_figs.py        (src/53b_topology_*.png are drawn first with plot53_topology.py)"""
import csv, io, json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V = os.path.dirname(os.path.dirname(L))
OLD, NEW = V + '/architecture_v49', V + '/architecture_v49b_fastagaps_2026-11-24'
OUT = L + '/figs'


def web(src, name, crop=None, width=2000):
    im = Image.open(src).convert('RGB')
    if crop:
        im = im.crop((0, 0, im.width, min(im.height, crop)))
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.quantize(colors=160, method=Image.MEDIANCUT, dither=Image.NONE).save(f'{OUT}/{name}.png', optimize=True)


def order2():
    R = list(csv.DictReader(open(V + '/run/cat53/o2/53b_o2_runs.tsv'), delimiter='\t'))
    fig, ax = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
    for a, G, title in zip(ax, ('Gar', 'Mac'), ('Gar (built with the old gap file)', 'Mac')):
        r = [x for x in R if x['run_id'].startswith(G) and x['q_bh_min50']]
        hit = [x for x in r if float(x['q_bh_min50']) <= 0.05 and float(x['order2_excess_bits']) >= 0.05]
        rest = [x for x in r if x not in hit]
        for rows, c, s in ((rest, '#9aa5b1', 14), (hit, '#c0392b', 26)):
            a.scatter([int(x['var_n_trans']) for x in rows], [float(x['order2_excess_bits']) for x in rows], s=s, c=c, alpha=0.8, linewidths=0)
        a.axhline(0.05, color='#333', lw=1, ls='--')
        a.set_xscale('log'); a.set_xticks([50, 100, 200, 500] if G == 'Mac' else [50, 100, 500, 2000]); a.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter()); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlabel('transitions between variants in the run', fontsize=11); a.set_title(title, fontsize=12)
        a.text(0.97, 0.96, f'red: second-order hit, {len(hit)} runs\ngrey: other tested runs, {len(rest)}', transform=a.transAxes, ha='right', va='top', fontsize=10)
        a.text(0.98, 0.042, 'hit threshold 0.05 bits', transform=a.get_yaxis_transform(), fontsize=9, ha='right', va='top')
    ax[0].set_ylabel('second-order gain above simulated chains (bits)', fontsize=11)
    fig.suptitle('Stage F second-order test: does the next copy depend on the two before it?', fontsize=12)
    fig.tight_layout(); fig.savefig(f'{OUT}/order2.png', dpi=200); plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    F = []

    def add(group, key, title, caption, src=None, **kw):
        if src:
            web(src, key, **kw)
        F.append(dict(group=group, key=key, title=title, caption=caption, file=f'figs/{key}.png'))

    ms = V + '/extras/thursday_multiscale_2026-11-23/figures/multiscale/Mac_run_Mac_SAT00626/Mac_run_Mac_SAT00626_network_coarse.png'
    add('f1', 't1_E09448', 'One array, two segments that behave differently', 'Mac_E09448. Nodes are monomer classes, arrows the next copy. The matrix below follows the same probabilities along the array. Legend and frame strip cut off because they overlap in the plot.',
        L + '/figs/src/53b_topology_Mac_E09448.png', crop=1400)
    add('f1', 't1_E00673', 'A variant-mixed array: classes with near-fixed successors', 'Mac_E00673, segments 1 and 2, before and after the class merge.', L + '/figs/src/53b_topology_Mac_E00673.png', crop=730)
    order2()
    add('f2', 'order2', 'Second-order test across runs', 'Each point is a tested run (at least 50 variant transitions). Drawn for this page from 53b_o2_runs.tsv of v4.9. Gar paths were broken at the false gaps.')
    add('mono', 'mono_Gar', 'Monomer transitions, Gar', 'Rebuilt 2026-11-25. Letters joined by consecutive copies; colour is the community. Identical to v4.9, because this graph does not read the gap file.', NEW + '/monomer_graph/monomer_graph_Gar_letter.png')
    add('mono', 'mono_Mac', 'Monomer transitions, Mac', 'From the same rebuild.', NEW + '/monomer_graph/monomer_graph_Mac_letter.png')
    add('assoc', 'ac_Gar_new', 'Features, coarse, Gar: rebuilt', 'FASTA gaps. 89 over-represented adjacencies (v4.9: 85; none lost, 4 gained).', NEW + '/assoc_graph_coarse_Gar.png')
    add('assoc', 'ac_Gar_old', 'Features, coarse, Gar: v4.9, old gaps', 'Kept for comparison. Do not quote.', OLD + '/assoc_graph_coarse_Gar.png')
    add('assoc', 'af_Gar_new', 'Features, fine, Gar: rebuilt', 'FASTA gaps. 582 over-represented adjacencies (v4.9: 587; 5 lost, none gained). Assembly-gap adjacencies 20 (v4.9: 68).', NEW + '/assoc_graph_fine_Gar.png')
    add('assoc', 'af_Gar_old', 'Features, fine, Gar: v4.9, old gaps', 'Kept for comparison. Do not quote.', OLD + '/assoc_graph_fine_Gar.png')
    add('assoc', 'ac_Mac', 'Features, coarse, Mac', 'Mac gap file was correct.', NEW + '/assoc_graph_coarse_Mac.png')
    add('assoc', 'af_Mac', 'Features, fine, Mac', 'Mac gap file was correct.', NEW + '/assoc_graph_fine_Mac.png')
    add('side', 'ms_626', 'Side lane: adjacencies of one array', 'Mac_SAT00626, coarse. Thursday multiscale lane, v4.9 coordinates.', ms)
    add('side', 'eg_Gar', 'Side lane: satellite family to E family, Gar', 'Exploratory, v4 E catalogue.', V + '/extras/E_genome_map_graph_2026-11-22/png/B1_SATfamily_E_graph_Gar.png')
    add('side', 'mssp', 'Side lane: locus similarity graph (MSSP)', 'No locus is linked by two or more significant indices. An empty graph is not evidence of no relationship.', V + '/extras/mssp_recurrence_2026-11-23/RESULTS/FIG_graph_2026-11-23.png')
    groups = [['f1', 'Stage F: transition graph (first order)'], ['f2', 'Stage F: second order'], ['mono', 'Monomer transition graph'],
              ['assoc', 'Feature association graph'], ['side', 'Side lanes']]
    io.open(L + '/figs_data.js', 'w', encoding='utf-8').write('window.SC_FIGS=' + json.dumps(dict(groups=groups, figs=F), indent=0) + ';\n')
    tot = sum(os.path.getsize(f'{OUT}/{f["key"]}.png') for f in F)
    for f in F:
        print(f['key'], round(os.path.getsize(f'{OUT}/{f["key"]}.png') / 1024), 'KB', Image.open(f'{OUT}/{f["key"]}.png').size)
    print('total MB', round(tot / 1e6, 2))


if __name__ == '__main__':
    main()
