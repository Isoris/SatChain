#!/usr/bin/env python
"""p8_report.py (2026-11-17, pattern 8): final tables, detector tables and one summary figure per genome.

Joins switches.tsv, inverted_blocks.tsv, evidence_paf_agp.tsv, evidence_hic.tsv, catalogue_switch_verdicts.tsv, homologous_arrays.tsv
into switch_summary.tsv (what each switch is; assembly or real; the one check that would settle it), writes the detector tables
(detector_<name>.tsv, shared first columns) and summary_<G>.pdf / .png. Every number drawn is in summary_numbers.tsv.
READ-ONLY except the output folder.
"""
import sys, os, csv, collections, datetime
import numpy as np
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(V, 'code')); sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
from p8_utils import detector_row, DETECTOR_COLUMNS
ARCH = os.path.join(V, 'architecture_2026-11-17'); OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
BAMBED = 'F:/data/manuscript_ready/_fusion_fission/junctions/remap_2026-11/input/regions_pm500kb.bed'
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(name, rows, first=None):
    cols = list(first or [])
    for r in rows:
        for c in r:
            if c not in cols: cols.append(c)
    with open(os.path.join(OUT, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
COL = {'direct_junction': '#C0392B', 'short_interruption': '#F28E2B', 'interruption': '#4E79A7', 'assembly_gap': '#3B3B3B'}
LAB = {'direct_junction': 'satellite directly against satellite (<= 100 bp between the arms)', 'short_interruption': 'short interruption (101-1,000 bp)', 'interruption': 'interruption (> 1 kb)',
       'assembly_gap': 'assembly gap within 200 bp'}

def main():
    SW = rd(os.path.join(OUT, 'switches.tsv')); BL = rd(os.path.join(OUT, 'inverted_blocks.tsv')); EV = {r['switch_id']: r for r in rd(os.path.join(OUT, 'evidence_paf_agp.tsv'))}
    HI = collections.defaultdict(list)
    try:
        for r in rd(os.path.join(OUT, 'evidence_hic.tsv')): HI[r.get('switch_id', '')].append(r)
    except Exception: pass
    CAT = rd(os.path.join(OUT, 'catalogue_switch_verdicts.tsv')); HOM = rd(os.path.join(OUT, 'homologous_arrays.tsv')); NUL = rd(os.path.join(OUT, 'block_position_null.tsv'))
    loci = {r['locus_id']: r for r in rd(os.path.join(ARCH, 'loci.tsv'))}
    bam = collections.defaultdict(list)
    if os.path.exists(BAMBED):
        for l in open(BAMBED):
            f = l.split()
            if len(f) >= 3: bam[f[0]].append((int(f[1]), int(f[2])))
    blk_of = {}
    for b in BL:
        for k in ('left_switch', 'right_switch'):
            if b[k]: blk_of.setdefault(b[k], []).append(b)
    tight = {s['switch_id']: (s['class'] == 'assembly_gap' and int(s['width_bp']) <= 10000) for s in SW}        # assembly gap with the two arms close to it
    rows = []
    for s in SW:
        e = EV.get(s['switch_id'], {}); sid = s['switch_id']; rec = int(s['recurrence_n']); paf = e.get('paf_reading', 'not tested'); bl = blk_of.get(sid, [])
        lo, hi = min(int(s['left_arm_end']), int(s['right_arm_start'])), max(int(s['left_arm_end']), int(s['right_arm_start']))
        inbam = any(a <= lo and hi <= b for a, b in bam.get(s['chrom'], []))
        # what it is
        if s['class'] == 'assembly_gap': what = 'at an assembly gap'
        elif s['class'] == 'direct_junction': what = f"satellite directly against satellite ({s['subclass']}, {s['orientation'].split(' (')[0]})"
        else: what = f"at an interruption of {int(s['width_bp']):,} bp" + (f" [{s['interval_features'].split(';')[0]}]" if s['interval_features'] else '')
        if rec >= 3: what += f'; same block in {rec} composite units of the locus'
        tb = [b for b in bl if b['terminal'] != 'internal']
        if tb: what += f"; bounds an inverted piece of {int(tb[0]['block_bp']):,} bp at the {tb[0]['terminal']} of the locus"
        if s['family_change'] == '1': what += f"; family changes ({s['family_left']} | {s['family_right']}, homologous)"
        if s['subfamily_change'] == '1': what += f"; subfamily changes ({s['subfamily_left']} | {s['subfamily_right']})"
        if s['frame'] != 'locus': what += f"; family {s['frame']} only (not homologous to the dominant family)"
        # assembly or real
        def boundary(x):
            """contig boundary: assembly gap next to the arms, or no assembly crosses it and contigs of >= 2 other assemblies end there"""
            ex = EV.get(x, {})
            return tight.get(x) or (str(ex.get('n_assemblies_spanning', '0')) == '0' and int(ex.get('n_assemblies_with_contig_end') or 0) >= 2)
        other = [(b['left_switch'] if b['right_switch'] == sid else b['right_switch']) for b in bl if b['terminal'] == 'internal']
        other_b = any(boundary(o) for o in other); mine_b = boundary(sid); flye = 'Flye' in paf
        kind_b = 'an assembly gap' if tight.get(sid) else 'a contig boundary without N (contigs of the other assemblies end here, none crosses)'
        mirrored = s['mirror_verdict'] in ('mirrored', 'weak')
        big_block = any(int(b['block_bp']) >= 10000 for b in bl if b['terminal'] == 'internal')             # a block that can be a contig of its own
        if s['class'] == 'assembly_gap' and int(s['width_bp']) > 10000:
            ar = 'undetermined'; why = f"the two arms are {int(s['width_bp']):,} bp apart with other sequence and an assembly gap between them"
            chk = 'long reads or a contig of another assembly crossing the assembly gap in one piece'
        elif flye:
            ar = 'likely real'; why = 'no assembly gap; an independent assembler (Flye) builds the same junction in one alignment block' + (f'; the junction recurs in {rec} units' if rec >= 3 else '')
            chk = 'HiFi reads crossing the junction with >= 2 kb on both sides (the same reads feed all assemblies, so reads are the last check)'
        elif rec >= 3:
            ar = 'likely real'; why = f'no assembly gap; the same junction (same monomer positions) is present in {rec} composite units'; chk = 'HiFi reads crossing one copy of the junction'
        elif mine_b and other_b and big_block:
            ar = 'likely assembly'; why = f'the breakpoint is {kind_b} and the other end of the inverted block is a contig boundary too: the block is a separate contig whose orientation was set by scaffolding'
            if mirrored: why += f"; note: the two arms are mirror images here ({s['mirror_diag']} % vs {s['mirror_offdiag']} %), which a true palindrome with an unassembled centre would also give"
            chk = 'long reads (ONT / HiFi) crossing the boundary into both contigs; none of the 6 PAF assemblies crosses it and Hi-C has too few unique contacts here'
        elif mine_b:
            ar = 'undetermined'; why = f'the breakpoint is {kind_b}; the other end of the block is not a contig boundary (or the block runs to the end of the locus)'
            chk = 'long reads (ONT / HiFi) crossing the boundary into both contigs'
        elif 'hifiasm' in paf:
            ar = 'undetermined'; why = 'no assembly gap; crossed by hifiasm unitigs only, not by Flye'; chk = 'HiFi reads crossing the junction with >= 2 kb on both sides'
        else:
            ar = 'undetermined'; why = f'no assembly gap in the interval, but no other assembly crosses it ({paf})'
            chk = 'HiFi / ONT reads crossing the junction with >= 2 kb on both sides (map reads to the junction +- 20 kb)'
        h = HI.get(sid, [])
        if h: why += '; Hi-C: ' + ', '.join(f"{x['hic_reading']} ({x['contacts_flank_near']} near / {x['contacts_flank_far']} far)" for x in h)
        if inbam: chk += ' [inside a +-500 kb junction window: read BAMs exist in remap_2026-11/bam]'
        L = loci[s['locus_id']]
        rows.append(dict(switch_id=sid, genome=s['genome'], chrom=s['chrom'], locus_id=s['locus_id'], arch_class=s['arch_class'], candidate_centromere_array=s['candidate_centromere_array'],
                         dominant_family=L['dominant_family'], breakpoint_start0=lo, breakpoint_end=hi, width_bp=s['width_bp'], polarity=s['polarity'], **{'class': s['class']}, subclass=s['subclass'], what_it_is=what,
                         recurrence_n=rec, monomer_pos_left_end=s['monomer_pos_left_end'], monomer_pos_right_start=s['monomer_pos_right_start'], same_monomer_position=s['same_monomer_position'],
                         mirror_verdict=s['mirror_verdict'], mirror_diag=s['mirror_diag'], mirror_offdiag=s['mirror_offdiag'], left_arm_bp=s['left_arm_bp'], right_arm_bp=s['right_arm_bp'],
                         same_catalogue_run=s['same_catalogue_run'], rel_pos_in_locus=s['rel_pos_in_locus'], spacer_reading=s['spacer_reading'], interval_features=s['interval_features'],
                         distance_to_nearest_AGP_gap_bp=e.get('distance_to_nearest_AGP_gap_bp', ''), paf_reading=paf, n_assemblies_spanning=e.get('n_assemblies_spanning', ''),
                         alignment_ends_at_contig_end=e.get('alignment_ends_at_contig_end', ''), alignment_ends_inside_contig=e.get('alignment_ends_inside_contig', ''), n_assemblies_with_contig_end=e.get('n_assemblies_with_contig_end', ''),
                         hic=' | '.join(f"{x['side']}: near {x['contacts_flank_near']}, far {x['contacts_flank_far']}, {x['hic_reading']}" for x in h), read_bam_available=int(inbam),
                         assembly_or_real=ar, reason=why, check_that_would_settle_it=chk))
    wr('switch_summary.tsv', rows)
    S = {r['switch_id']: r for r in rows}; raw = {s['switch_id']: s for s in SW}
    # ---- detector tables
    perloc = collections.Counter(s['locus_id'] for s in SW)
    def conf(s): return 'clear' if (min(int(s['left_arm_bp']), int(s['right_arm_bp'])) >= 2 * int(s['unit_bp_left']) and min(float(s['left_arm_identity'] or 0), float(s['right_arm_identity'] or 0)) >= 75) else 'weak'
    d1 = [detector_row('strand_switch', r['genome'], r['locus_id'], r['chrom'], r['breakpoint_start0'], r['breakpoint_end'], r['class'] + (':' + r['subclass'] if r['subclass'] else ''), count=r['recurrence_n'],
                       frequency=round(perloc[r['locus_id']] / max(1, int(loci[r['locus_id']]['span_bp'])) * 1e5, 3), confidence=conf(raw[r['switch_id']]),
                       evidence=dict(polarity=r['polarity'], width_bp=r['width_bp'], N_within_200bp=raw[r['switch_id']]['N_bp_within_200bp'], family_left=raw[r['switch_id']]['family_left'], family_right=raw[r['switch_id']]['family_right'],
                                     left_arm_bp=r['left_arm_bp'], right_arm_bp=r['right_arm_bp'], left_arm_identity=raw[r['switch_id']]['left_arm_identity'], right_arm_identity=raw[r['switch_id']]['right_arm_identity'], paf=r['paf_reading']),
                       switch_id=r['switch_id'], candidate_centromere_array=r['candidate_centromere_array'], arch_class=r['arch_class'], what_it_is=r['what_it_is'], assembly_or_real=r['assembly_or_real'],
                       frequency_unit='switches per 100 kb of locus; count = units of the locus carrying the same block') for r in rows]
    wr('detector_strand_switch.tsv', d1, DETECTOR_COLUMNS)
    d2 = [detector_row('inversion_junction', r['genome'], r['locus_id'], r['chrom'], r['breakpoint_start0'], r['breakpoint_end'], r['subclass'] + ', ' + r['polarity'], count=r['recurrence_n'], frequency='',
                       confidence=conf(raw[r['switch_id']]), evidence=dict(width_bp=r['width_bp'], monomer_pos_left_end=r['monomer_pos_left_end'], monomer_pos_right_start=r['monomer_pos_right_start'],
                                                                         same_monomer_position=r['same_monomer_position'], mirror=r['mirror_verdict'], mirror_diag=r['mirror_diag'], mirror_offdiag=r['mirror_offdiag'], paf=r['paf_reading']),
                       switch_id=r['switch_id'], candidate_centromere_array=r['candidate_centromere_array'], family=raw[r['switch_id']]['family_left'], unit_bp=raw[r['switch_id']]['unit_bp_left'],
                       same_catalogue_run=r['same_catalogue_run'], assembly_or_real=r['assembly_or_real']) for r in rows if r['class'] == 'direct_junction']
    wr('detector_inversion_junction.tsv', d2, DETECTOR_COLUMNS)
    d3 = [detector_row('mirrored_arms', r['genome'], r['locus_id'], r['chrom'], r['breakpoint_start0'], r['breakpoint_end'], r['mirror_verdict'], count=raw[r['switch_id']]['mirror_n_chunks'], frequency=raw[r['switch_id']]['mirror_rows_best'],
                       confidence=raw[r['switch_id']]['mirror_delta'], evidence=dict(chunk_bp=raw[r['switch_id']]['mirror_chunk_bp'], diag=r['mirror_diag'], offdiag=r['mirror_offdiag'], first_chunk=raw[r['switch_id']]['mirror_first_chunk'], junction_class=r['class']),
                       switch_id=r['switch_id'], frequency_unit='share of chunks whose mirror partner is their best match; count = chunks per arm; confidence = diagonal minus off-diagonal identity (points)') for r in rows]
    wr('detector_mirrored_arms.tsv', d3, DETECTOR_COLUMNS)
    d4 = []
    for b in BL:
        nu = int(loci[b['locus_id']].get('n_units') or 0); rec = int(b['recurrence_n'])
        d4.append(detector_row('inverted_block', b['genome'], b['locus_id'], b['chrom'], b['block_start0'], b['block_end'], b['terminal'] + (' recurrent' if rec >= 3 else ''), count=rec,
                               frequency=round(rec / nu, 3) if (rec >= 3 and nu) else '', confidence='clear' if int(b['confident_bp']) >= 400 else 'weak',
                               evidence=dict(block_bp=b['block_bp'], rel_mid=b['rel_mid'], left_class=b['left_class'], right_class=b['right_class'], phase_in_place=b['phase_consistent_in_place_inversion'],
                                             d_block_end_vs_left_flank=b['phase_d_block_end_vs_left_flank'], d_block_start_vs_right_flank=b['phase_d_block_start_vs_right_flank']),
                               left_switch=b['left_switch'], right_switch=b['right_switch'], block_bp=b['block_bp'], frame=b['frame'], candidate_centromere_array=b['candidate_centromere_array'],
                               frequency_unit='copies of the block per composite unit of the locus (recurrent blocks only)'))
    wr('detector_inverted_block.tsv', d4, DETECTOR_COLUMNS)
    d5 = [detector_row('catalogue_strand_check', r['genome'], r['locus_id'], r['chrom'], r['between_start0'], r['between_end'], r['verdict'].split(':')[0].split(' (')[0], count=1, frequency='',
                       confidence='clear' if not r['verdict'].startswith('undetermined') else 'weak',
                       evidence=dict(catalogue=r['catalogue_strand_left'] + r['catalogue_strand_right'], scan=r['scan_strand_left'] + r['scan_strand_right'], windows_left=r['scan_windows_left'], windows_right=r['scan_windows_right'],
                                     catalogue_minority_left=r['catalogue_minority_left'], catalogue_minority_right=r['catalogue_minority_right']),
                       verdict=r['verdict'], run_left=r['run_left'], run_right=r['run_right'], family_left=r['family_left'], family_right=r['family_right'], matched_switch=r['matched_switch'],
                       candidate_centromere_array=r['candidate_centromere_array']) for r in CAT]
    wr('detector_catalogue_strand_check.tsv', d5, DETECTOR_COLUMNS)
    d6 = [detector_row('homologous_array_orientation', 'Gar|Mac', r['gar_locus'] + '|' + r['mac_locus'], r['gar_chrom'] + '|' + r['mac_chrom'], r['gar_start0'], r['gar_end'], r['result'].split(' (')[0], count=1, frequency='',
                       confidence='weak' if 'mixed' in r['result'] or abs(float(r['synteny_rho'])) < 0.9 else 'clear',
                       evidence=dict(gar_strand=r['gar_major_strand'], mac_strand=r['mac_major_strand'], representatives=r['representatives_relation'], id_fwd=r['representatives_identity_fwd'], id_rev=r['representatives_identity_rev'],
                                     synteny_rho=r['synteny_rho'], anchors=f"{r['anchors_left']}+{r['anchors_right']}"),
                       gar_family=r['gar_family'], mac_family=r['mac_family'], mac_start0=r['mac_start0'], mac_end=r['mac_end'], gar_candidate_centromere_array=r['gar_candidate_centromere_array'],
                       mac_candidate_centromere_array=r['mac_candidate_centromere_array']) for r in HOM if r.get('mac_locus')]
    wr('detector_homologous_array_orientation.tsv', d6, DETECTOR_COLUMNS)
    # ---- numbers + figure per genome
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
    NUM = []
    def num(G, panel, what, value): NUM.append(dict(genome=G, panel=panel, quantity=what, value=value))
    for G in ('Gar', 'Mac'):
        R = [r for r in rows if r['genome'] == G]; C = [r for r in CAT if r['genome'] == G]; B = [b for b in BL if b['genome'] == G]
        fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.965, f'Strand switches in satellite loci of {G}: what they are', fontsize=15, fontweight='bold')
        nloc = sum(1 for l in loci.values() if l['genome'] == G and l['unit_scale'].startswith('satellite'))
        fig.text(0.03, 0.925, f"{nloc} loci with unit > 60 bp scanned window by window against the family representatives (both strands). {len(C)} switches between consecutive catalogue runs were re-tested; "
                 f"\n{len(R)} switches are found by the scan ({sum(1 for r in R if r['candidate_centromere_array'] == '1')} in candidate centromere arrays).", fontsize=8)
        # A catalogue verdicts
        ax = fig.add_axes([0.42, 0.66, 0.13, 0.20]); vc = collections.Counter(r['verdict'].split(' (')[0] if r['verdict'].startswith('confirmed') else r['verdict'].split(' (')[0] for r in C)
        order = [k for k, _ in vc.most_common()]; cols = ['#59A14F' if k.startswith('confirmed') else ('#E15759' if k.startswith('rejected') else '#BAB0AC') for k in order]
        ax.barh(range(len(order)), [vc[k] for k in order], color=cols); ax.set_yticks(range(len(order))); ax.set_yticklabels([k.replace(' against the family representative', '').replace(': ', ':\n') for k in order], fontsize=6); ax.invert_yaxis()
        for i, k in enumerate(order): ax.text(vc[k] + 0.5, i, str(vc[k]), va='center', fontsize=7); num(G, 'A', 'catalogue switches: ' + k, vc[k])
        ax.set_xlabel('X AXIS = CATALOGUE SWITCHES', fontweight='bold'); ax.set_title('A. Catalogue switches re-tested', loc='left', fontsize=9, fontweight='bold')
        ax.legend(handles=[Patch(color='#59A14F', label='confirmed'), Patch(color='#E15759', label='rejected'), Patch(color='#BAB0AC', label='not analysed / undetermined')], fontsize=6, frameon=False, loc='upper left', bbox_to_anchor=(-3.05, 0.22), title='Panel A colours', title_fontsize=6)
        # B classes
        ax = fig.add_axes([0.64, 0.66, 0.33, 0.20]); cl = ['direct_junction', 'short_interruption', 'interruption', 'assembly_gap']
        sing = [sum(1 for r in R if r['class'] == c and r['recurrence_n'] < 3) for c in cl]; recu = [sum(1 for r in R if r['class'] == c and r['recurrence_n'] >= 3) for c in cl]
        ax.bar(range(4), sing, color=[COL[c] for c in cl]); ax.bar(range(4), recu, bottom=sing, color=[COL[c] for c in cl], alpha=0.45, hatch='///', edgecolor='white')
        for i, c in enumerate(cl):
            ax.text(i, sing[i] + recu[i] + 0.4, f'{sing[i]} single\n{recu[i]} recurrent', ha='center', fontsize=6.5); num(G, 'B', f'scan switches {c}: single', sing[i]); num(G, 'B', f'scan switches {c}: recurrent in the composite unit', recu[i])
        ax.set_xticks(range(4)); ax.set_xticklabels(['satellite against\nsatellite (<= 100 bp)', 'short interruption\n(101-1,000 bp)', 'interruption\n(> 1 kb)', 'assembly gap\nwithin 200 bp'], fontsize=6.5)
        ax.set_ylabel('Y AXIS = NUMBER OF SWITCHES', fontweight='bold'); ax.set_ylim(0, max(1, max(a + b for a, b in zip(sing, recu))) * 1.25)
        ax.set_title('B. What lies at the breakpoint (scan switches)', loc='left', fontsize=9, fontweight='bold')
        ax.legend(handles=[Patch(color=COL[c], label=LAB[c]) for c in cl] + [Patch(facecolor='#888888', alpha=0.45, hatch='///', edgecolor='white', label='same block in >= 3 composite units of the locus (one event, copied)')], fontsize=5.8, frameon=False, loc='upper right')
        # C block lengths
        ax = fig.add_axes([0.07, 0.36, 0.40, 0.20]); bins = np.logspace(2, 6, 25); cats = [('internal', '#4E79A7', 'internal block (two breakpoints)'), ('end', '#F28E2B', 'block at the end of the locus (one breakpoint)')]
        vi = [int(b['block_bp']) for b in B if b['terminal'] == 'internal']; ve = [int(b['block_bp']) for b in B if b['terminal'] != 'internal']
        ax.hist([vi, ve], bins=bins, stacked=True, color=[c[1] for c in cats], label=[c[2] for c in cats]); ax.set_xscale('log')
        ax.set_xlabel('X AXIS = LENGTH OF THE INVERTED BLOCK (bp, minority strand of the locus)', fontweight='bold'); ax.set_ylabel('Y AXIS = BLOCKS', fontweight='bold'); ax.legend(fontsize=6, frameon=False)
        ax.set_title(f'C. Size of inverted blocks (n = {len(B)}; median {int(np.median([int(b["block_bp"]) for b in B])) if B else 0:,} bp)', loc='left', fontsize=9, fontweight='bold')
        num(G, 'C', 'inverted blocks', len(B)); num(G, 'C', 'internal blocks', len(vi)); num(G, 'C', 'blocks at a locus end', len(ve)); num(G, 'C', 'median block bp', int(np.median(vi + ve)) if B else 0)
        num(G, 'C', 'blocks <= 1 kb', sum(1 for x in vi + ve if x <= 1000)); num(G, 'C', 'blocks >= 20 kb', sum(1 for x in vi + ve if x >= 20000))
        # D position
        ax = fig.add_axes([0.56, 0.36, 0.41, 0.20]); nr = [b for b in B if int(b['recurrence_n']) < 3]
        ax.hist([float(b['rel_mid']) for b in nr], bins=np.linspace(0, 1, 11), color='#76B7B2', label='non-recurrent inverted blocks (midpoint)')
        nl = next((r for r in NUL if r['set'] == 'non-recurrent blocks' and r['genome'] == G), None)
        if nl:
            exp = float(nl['expected_outer_tenth']) / 2; ax.plot([0, 0.1], [exp, exp], color='#3B3B3B', lw=1.5, label='expected per outer tenth, blocks placed at random in their locus'); ax.plot([0.9, 1], [exp, exp], color='#3B3B3B', lw=1.5)
            ax.text(0.5, 0.92, f"outer tenths: {nl['observed_mid_in_outer_tenth']} of {nl['n_blocks']} observed, {nl['expected_outer_tenth']} expected (p = {nl['p_one_sided']}, {2000} placements)", transform=ax.transAxes, ha='center', fontsize=7)
            for k in ('n_blocks', 'observed_mid_in_outer_tenth', 'expected_outer_tenth', 'p_one_sided', 'observed_terminal_blocks'): num(G, 'D', 'non-recurrent blocks: ' + k, nl[k])
        ax.set_xlabel('X AXIS = POSITION OF THE BLOCK IN ITS LOCUS (0 = left end, 1 = right end)', fontweight='bold'); ax.set_ylabel('Y AXIS = BLOCKS', fontweight='bold'); ax.legend(fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 0.88))
        ax.set_title('D. Inverted blocks sit at the ends of loci', loc='left', fontsize=9, fontweight='bold')
        # E candidate centromere verdicts as text table
        cen = [r for r in R if r['candidate_centromere_array'] == '1']; fig.text(0.03, 0.285, f'E. Candidate centromere arrays: {len(cen)} switches', fontsize=9, fontweight='bold')
        grp = collections.OrderedDict()
        for r in cen: grp.setdefault((r['chrom'], r['locus_id'], r['class'], r['assembly_or_real'], r['recurrence_n'] >= 3), []).append(r)
        y = 0.262; fig.text(0.03, y, 'chromosome   locus   switches   breakpoint   verdict   first breakpoint (start0)', fontsize=6.5, color='#555555'); y -= 0.017
        vcol = {'likely real': '#2E7D32', 'likely assembly': '#C0392B', 'undetermined': '#555555'}
        for (c, k, cls_, ar, rec), v in list(grp.items())[:13]:
            fig.text(0.03, y, f"{c}   {k}   {len(v)} x {LAB[cls_].split(' (')[0]}{' (recurrent in the unit)' if rec else ''}   {v[0]['breakpoint_start0']:,}", fontsize=6.5)
            fig.text(0.55, y, ar, fontsize=6.5, color=vcol[ar], fontweight='bold'); fig.text(0.64, y, v[0]['reason'][:118], fontsize=5.6, color='#333333'); y -= 0.0165
        for ar in vcol: num(G, 'E', 'candidate centromere switches: ' + ar, sum(1 for r in cen if r['assembly_or_real'] == ar))
        for ar in vcol: num(G, 'E', 'all switches: ' + ar, sum(1 for r in R if r['assembly_or_real'] == ar))
        fig.text(0.03, 0.035, 'Verdict colours: green = likely real, red = likely assembly, grey = undetermined. Full list with the settling check: switch_summary.tsv. Numbers drawn: summary_numbers.tsv.', fontsize=6.5)
        # legend panel on the left of A: mirror + junction numbers
        dj = [r for r in R if r['class'] == 'direct_junction']; mv = collections.Counter(r['mirror_verdict'] for r in R)
        txt = [f'Scan switches: {len(R)}', f"  in the same catalogue run: {sum(1 for r in R if r['same_catalogue_run'] == '1')}", f'  satellite against satellite: {len(dj)}',
               f"    both arms break at the same monomer position: {sum(1 for r in dj if r['same_monomer_position'] == '1')}", f"  arms mirrored: {mv['mirrored']}; not mirrored: {mv['not mirrored']}",
               f"    weak: {mv['weak']}; arms too short to test: {mv['arms too short']}", f"  crossed by a Flye assembly: {sum(1 for r in R if 'Flye' in r['paf_reading'])}"]
        fig.text(0.03, 0.87, '\n'.join(txt), fontsize=7, va='top', linespacing=1.5)
        num(G, 'text', 'scan switches', len(R)); num(G, 'text', 'scan switches inside one catalogue run', sum(1 for r in R if r['same_catalogue_run'] == '1')); num(G, 'text', 'direct junctions', len(dj))
        num(G, 'text', 'direct junctions, same monomer position on both arms', sum(1 for r in dj if r['same_monomer_position'] == '1'))
        for k in ('mirrored', 'not mirrored', 'weak', 'arms too short'): num(G, 'text', 'mirror test: ' + k, mv[k])
        num(G, 'text', 'crossed by a Flye assembly', sum(1 for r in R if 'Flye' in r['paf_reading']))
        fig.text(0.97, 0.012, f"p8_report.py {datetime.date.today()} | inputs: architecture_2026-11-17 (loci, features), denovo_final_2026-11-17 representatives, fClaHyb_{G}_LG.fa, remap_2026-11 PAFs | tables: P8_strand_switches/", fontsize=5.5, color='#555555', ha='right')
        fig.savefig(os.path.join(OUT, f'summary_{G}.pdf')); fig.savefig(os.path.join(OUT, f'summary_{G}.png'), dpi=450); plt.close(fig)
    wr('summary_numbers.tsv', NUM)
    print(collections.Counter((r['genome'], r['candidate_centromere_array'], r['assembly_or_real']) for r in rows))
main()
