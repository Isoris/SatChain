#!/usr/bin/env python3
"""tests/test_nonb_fixture.py (SatChain v5.0, lane F6, 2026-11-30): THE SYNTHETIC FIXTURE of the non-B lane, shared by the tests of
nonb_scan / nonb_variants / nonb_compose / nonb_ends / nonb_gates. build(dir) writes a small genome and the chain tables the lane
reads, in the column layout of the real stages (e_scan, e_library + e_measures, cmc_run, run_family). Nothing here is project data.

Genome Tst: LG01 to LG05 (placed, 40 kb each) and scaffold_9 (unplaced, 8 kb); background = random A/C/G/T.
(AC)n compound blocks, each = tract, E copy, tract, E copy ...; tracts of 40 bp. E elements (planted, so the answer is known):
  E1  GGGATGGGTAATGGGTAGGG      a G-run motif AND a perfect mirror repeat (arms 10, spacer 0) INSIDE the element; some copies carry two
                                substitutions that break both (round F6b: the mirror-repeat track passes its control cells, so the planted
                                position effect is visible in a track that may enter the test family)
  E2  TTTTGTGTGTGTCA            its (GT)n pairs with the (AC)n tract before it: inverted repeat ACROSS the tract-E boundary (junction_spanning)
  E3  TCATTCAATCTTACTTCA        no planted motif (the negative element)
  E4  TTAGGGTTAGGGTTAGGGTTAGGG  telomeric repeat inside an element (must carry telomeric_repeat_overlap)
Blocks: per placed chromosome 4 end-proximal blocks (first / last 10 %) and 3 internal ones; E1 in blocks 0, 2, 3, 5 and E3 in
blocks 1, 4, 6 of each chromosome (both families at both positions). PLANTED POSITION EFFECT (default): in END-PROXIMAL blocks every
E1 copy is intact, in INTERNAL blocks 3 of 4 E1 copies are the broken variant, so the G-run motif density of family E1 is higher near
the ends (the positive control of the comparison). balanced=True: 1 in 4 copies broken everywhere (the negative control).
E2 replaces E3 in block 4 of LG01, E4 in block 4 of LG02.
Special cases: LG01 block 0 starts 30 bp after the contig start (window clipped at the contig start); an assembly gap of 200 N ends 70 bp
before the first E4 copy (LG02 block 4: its windows of 100 and 200 bp are clipped by the gap); LG04 block 1 lies on the - strand
(the genome holds the reverse complement; the copies are listed in the motif reading with flank_strand '-'); two E1 copies 6 bp apart in LG03 block 2 (E-E junction);
LG03 has an assembly gap 2 kb from its right end (unknown end); a library module whose sequence does NOT match the genome
(must be NOT_TESTED) and one without coordinates.
Run as a script it builds the fixture in a temp folder and prints what it wrote."""
import os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
E = dict(E1='GGGATGGGTAATGGGTAGGG', E2='TTTTGTGTGTGTCA', E3='TCATTCAATCTTACTTCA', E4='TTAGGGTTAGGGTTAGGGTTAGGG')
E1_BROKEN = 'GGGATGAGTAATGGGTAGTG'; G = 'Tst'; TRACT = 'AC' * 20; CHROM_BP = 40000


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')


def build(root, seed=20261130, balanced=False, telomeres=True, chroms_n=5):
    """-> dict of paths and of the planted truth"""
    import hashlib
    RC = lambda x: x.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    R = random.Random(seed); rs = lambda k: ''.join(R.choice('ACGT') for _ in range(k)); root = root.replace('\\', '/')
    chroms = {}; copies = []; compounds = []; modules = []; runs = []; truth = dict(blocks=[], gap_clip=None, contig_clip=None, ee=None)
    bid = 0
    for ci, c in enumerate(('LG01', 'LG02', 'LG03', 'LG04', 'LG05')[:chroms_n]):
        seq = list(rs(CHROM_BP)); places = [30 if ci == 0 else 1500, 3200, 12000, 20000, 27000, 36500, 38500][:7]; kinds = ['end', 'end', 'int', 'int', 'int', 'end', 'end']
        for bi, (at, kind) in enumerate(zip(places, kinds)):
            el = 'E1' if bi in (0, 2, 3, 5) else 'E3'
            if c == 'LG01' and bi == 4: el = 'E2'
            if c == 'LG02' and bi == 4: el = 'E4'
            minus = c == 'LG04' and bi == 1      # this block lies on the - strand: the genome holds the reverse complement, the scan's copies are in the motif reading (flank_strand '-')
            if minus: el = 'E1'
            s = TRACT; cps = []; ncopy = 6
            for k in range(ncopy):
                e = E[el]; div = 0.0
                if el == 'E1' and ((k % 4 == 3) if balanced else (kind == 'int' and k % 4 != 0)): e = E1_BROKEN; div = 11.1
                a = at + len(s); s += e; cps.append((a, a + len(e), e, div))
                if c == 'LG03' and bi == 2 and k == 2: s += 'ACACAC'; a = at + len(s); s += E[el]; cps.append((a, a + len(E[el]), E[el], 0.0))      # an E-E junction: two copies 6 bp apart
                s += TRACT
            if minus: s = RC(s); cps = [(at + len(s) - (b - at), at + len(s) - (a - at), e, div) for a, b, e, div in cps][::-1]; truth['minus_block'] = (c, bid + 1)
            seq[at:at + len(s)] = list(s); bid += 1; blk = dict(genome=G, motif='AC', block=bid, chrom=c, start0=at, end=at + len(s), length_bp=len(s), compound_type=el, **{'class': 'compound'})
            compounds.append(blk); truth['blocks'].append(dict(block=bid, chrom=c, start0=at, end=at + len(s), kind=kind, element=el, copies=len(cps)))
            for a, b, e, div in cps: copies.append(dict(genome=G, motif='AC', element=el, block=bid, chrom=c, start0=a, end=b, flank_strand='-' if minus else '+', cluster=1, divergence_pct=div, sequence_motif_reading=e))
            for k in range(len(cps) - 1 if not minus else 0):
                modules.append(dict(module=f'{G}_AC_b{bid}_m{k}', genome=G, species='Testus fixturus', motif='AC', block=bid, chrom=c, start0=cps[k][0], end=cps[k + 1][0], unit_source='anchor_cut', read_on_minus_strand='False',
                                    full_module='yes' if 0 < k < len(cps) - 2 else 'no', homology_group=f'HG_{el}', element_path=el + ('' if cps[k][3] == 0 else '*')))
            runs.append(dict(genome=G, chrom=c, run_id=f'{G}_run{bid}', array_id=f'{G}_arr{bid}', start0=at - (10 if at >= 10 else 0), end=at + len(s) + 10, catalogue_family='TstSat01' if el in ('E1', 'E3') else 'TstSat02', E_state='E_detected',
                             n_E_instances=len(cps), n_E_families=1, E_family_composition=f'{el}:{len(cps)}'))
            if c == 'LG02' and bi == 4: seq[at - 230:at - 30] = list('N' * 200); truth['gap_clip'] = (c, cps[0][0], at - 30)      # (chromosome, left edge of the first E4 copy, end of the assembly gap 70 bp before it)
            if c == 'LG01' and bi == 0: truth['contig_clip'] = (c, cps[0][0])
        if c == 'LG03': seq[CHROM_BP - 2200:CHROM_BP - 2000] = list('N' * 200)
        chroms[c] = ''.join(seq)
    chroms['scaffold_9'] = rs(3000) + TRACT + E['E1'] + TRACT + E['E1'] + TRACT + rs(3000)
    a0 = 3000 + 40; bid += 1; L1 = len(E['E1'])
    for k in range(2): copies.append(dict(genome=G, motif='AC', element='E1', block=bid, chrom='scaffold_9', start0=a0 + k * (40 + L1), end=a0 + k * (40 + L1) + L1, flank_strand='+', cluster=1, divergence_pct=0.0, sequence_motif_reading=E['E1']))
    compounds.append(dict(genome=G, motif='AC', block=bid, chrom='scaffold_9', start0=3000, end=3000 + 40 * 3 + 2 * L1, length_bp=120 + 2 * L1, compound_type='E1', **{'class': 'compound'}))
    for r in runs:
        r['run_total_bp'] = r['end'] - r['start0']; r['run_nonN_bp'] = r['run_total_bp'] - chroms[r['chrom']][r['start0']:r['end']].count('N')
    # ---- files
    fa = f'{root}/genome/{G}.fa'; os.makedirs(os.path.dirname(fa), exist_ok=True); off = 0
    with open(fa, 'w', encoding='ascii', newline='\n') as fh, open(fa + '.fai', 'w', encoding='ascii', newline='\n') as fi:
        for c, s in chroms.items():
            h = f'>{c}\n'; fh.write(h); off += len(h); fi.write(f'{c}\t{len(s)}\t{off}\t60\t61\n')
            for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
            off += len(s) + (len(s) + 59) // 60
    gaps = f'{root}/genome/{G}.gaps.bed'
    with open(gaps, 'w', encoding='ascii', newline='\n') as fh:
        for c, s in chroms.items():
            i = s.find('N')
            while i >= 0:
                j = i
                while j < len(s) and s[j] == 'N': j += 1
                fh.write(f'{c}\t{i}\t{j}\n'); i = s.find('N', j)
    comp = f'{root}/epath/compounds'
    wr(f'{comp}/{G}_element_copies.tsv', ['genome', 'motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'cluster', 'divergence_pct', 'sequence_motif_reading'], copies)
    wr(f'{comp}/{G}_compounds.tsv', ['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'compound_type', 'class'], compounds)
    wr(f'{root}/epath/module_conservation/module_inventory.tsv', ['module', 'genome', 'species', 'motif', 'block', 'chrom', 'start0', 'end', 'unit_source', 'read_on_minus_strand', 'full_module', 'homology_group', 'element_path'], modules)
    lib = []
    for el, s in E.items():
        lid = f'{G}_E_AC_{hashlib.sha1(s.encode()).hexdigest()[:8]}'; first = next(m for m in modules if m['element_path'] == el and m['full_module'] == 'yes')
        lib.append(dict(library_id=lid, entry_type='E_element', genome=G, sequence=s, length_bp=len(s), motif='AC', scan_name=el, status='CONFIRMED', promotion_state='PROMOTED' if el in ('E1', 'E2') else 'NOT_PROMOTED',
                        evidence_label_promoted='not_applicable'))
        ms = chroms[first['chrom']][first['start0']:first['end']]
        lib.append(dict(library_id=lid.replace('_E_', '_CM_'), entry_type='compound_module', genome=G, sequence=ms, length_bp=len(ms), motif='AC', scan_name=el, E_library_id=lid, instance=f"{first['chrom']}:{first['start0']}-{first['end']}",
                        status='module_support in 1 of 1 tested blocks', promotion_state='NOT_PROMOTED', evidence_label_promoted='unresolved'))
    lib.append(dict(library_id=f'{G}_CM_AC_badseq00', entry_type='compound_module', genome=G, sequence='ACGT' * 15, length_bp=60, motif='AC', scan_name='E3', E_library_id=lib[4]['library_id'], instance='LG02:5000-5060', promotion_state='NOT_PROMOTED'))
    lib.append(dict(library_id=f'{G}_CM_AC_nocoord0', entry_type='compound_module', genome=G, sequence='', length_bp='', motif='AC', scan_name='E3', E_library_id=lib[4]['library_id'], instance='', promotion_state='NOT_PROMOTED'))
    wr(f'{root}/epath/library/E_library.tsv', ['library_id', 'entry_type', 'genome', 'sequence', 'length_bp', 'motif', 'scan_name', 'status', 'E_library_id', 'instance', 'promotion_state', 'evidence_label_promoted'], lib, ['fixture E library (lane F6 tests)'])
    wr(f'{root}/run_family/{G}/satDNA_E_composition_by_locus.tsv', ['genome', 'chrom', 'run_id', 'array_id', 'start0', 'end', 'catalogue_family', 'run_total_bp', 'run_nonN_bp', 'E_state', 'n_E_instances', 'n_E_families', 'E_family_composition'], runs)
    telo = f'{root}/genome/{G}.telomere_boundaries.tsv'
    if telomeres:      # every end validated except LG03 right (LG03 also has an assembly gap near that end: an unknown end) and LG05 right (an assembly end without telomere: not a confident end; its loci enter only the all-assembly-ends sensitivity run)
        nv = (('LG03', 'right'), ('LG05', 'right'))      # columns as in the chain's table of lane L08 (telomere_boundaries_fClaHyb_v1.0.2): an end without telomere has an EMPTY boundary0 and end_state no_block_assembly_end
        wr(telo, ['genome', 'chrom', 'chrom_end', 'boundary0', 'status', 'end_state', 'chrom_length_bp', 'placed_chromosome'],
           [dict(genome=G, chrom=c, chrom_end=e, boundary0='' if (c, e) in nv else (20 if e == 'left' else CHROM_BP - 20), status='not_validated' if (c, e) in nv else 'validated', end_state='no_block_assembly_end' if (c, e) in nv else 'telomere_block',
                 chrom_length_bp=CHROM_BP, placed_chromosome='yes') for c in ('LG01', 'LG02', 'LG03', 'LG04', 'LG05')[:chroms_n] for e in ('left', 'right')], ['fixture: telomere boundaries in the column layout of the chain table (lane L08)'])
    return dict(root=root, fasta=fa, gaps=gaps, library=f'{root}/epath/library', compounds=comp, modules=f'{root}/epath/module_conservation', cr2=f'{root}/run_family', telomeres=telo if telomeres else '', out=f'{root}/epath/nonb', truth=truth,
                chroms=chroms, copies=copies, modules_rows=modules, lib=lib, runs=runs, genome=G)


def rd(path):
    import csv
    if not os.path.exists(path): return []
    with open(path, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=chr(9)))


def run(script, *args, expect=0):
    """one stage as its own process (as the driver runs it). -> (exit code, output)"""
    import subprocess
    r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(CODE, script)] + [str(x) for x in args], capture_output=True, text=True, encoding='utf-8', errors='replace')
    if expect is not None and r.returncode != expect: print(f'!! {script} exit {r.returncode}' + chr(10) + (r.stdout + r.stderr)[-3000:], flush=True)
    return r.returncode, r.stdout + r.stderr


def gargs(f): return ['--genomes', f['genome'], '--fasta', f"{f['genome']}={f['fasta']}", '--gaps', f"{f['genome']}={f['gaps']}"]
def largs(f): return ['--library', f['library'], '--compounds', f['compounds'], '--modules', f['modules'], '--out', f['out']]


if __name__ == '__main__':
    import tempfile
    d = tempfile.mkdtemp(prefix='satchain_test_nonb_fixture_'); f = build(d)
    print(f"fixture in {f['root']}: {len(f['chroms'])} sequences, {len(f['copies'])} E copies, {len(f['modules_rows'])} modules, {len(f['lib'])} library entries, {len(f['runs'])} satDNA runs; gap clip {f['truth']['gap_clip']}")
