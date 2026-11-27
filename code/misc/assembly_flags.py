"""misc/assembly_flags.py (2026-11-17): a small extra of SatChain, not part of the chain: assembly gaps and fragments inside satellite
arrays that could be flipped (author: "we need a small table of assembly gaps and fragments that could be flipped"; "a small assembly
repair module within SatChain, extra really; put in misc").
It only FLAGS. It does not edit the assembly: a satellite array changes strand at a place where the assembly has a gap or a contig
join, so the block between two such places may have been put in the wrong orientation by scaffolding (or may be a real inversion or
palindrome). Long reads crossing the boundary decide.
Input = the strand-switch tables of the strand-switch detector (patterns_*/P8_strand_switches/: switch_summary.tsv,
inverted_blocks.tsv; functions in code/satutils_contrib/p8_utils.py).
Outputs in <out>/:
  fragments_that_could_be_flipped.tsv   one row per fragment: where, size, array, family, candidate centromere array, what bounds it
                                        on each side, whether the two arms mirror each other, flag (likely assembly / undetermined)
  breakpoints_at_gaps_or_joins.tsv      one row per breakpoint at an assembly gap or flagged: what lies there, other assemblies
                                        spanning it or ending there, the check that would settle it
  assembly_gaps_in_arrays.tsv           one row per assembly gap lying inside a satellite array, with a plain call: looks reversed /
                                        cannot tell / looks real / looks good (same strand on both sides) / not checked
  assembly_gaps_and_possible_flips.xlsx the three tables (house style)
usage: assembly_flags.py          (no argument: inputs are found in the project folder; every one can be given, see -h)
(or: satchain.py asm-repair ...). Results go to --out, never into code/."""
import sys, os, csv, collections, argparse
ap = argparse.ArgumentParser(description='Flag assembly gaps and fragments inside satellite arrays that could be flipped. It only flags; the assembly is not edited.')
ap.add_argument('--switches', help='folder of the strand-switch detector; default: the newest one found in the project folder')
ap.add_argument('--loci', help='table of satellite arrays; default: the newest loci.tsv found in the project folder')
ap.add_argument('--gaps', action='append', default=[], metavar='GENOME=BED', help='assembly gaps as BED; default: the gaps.<genome> lines of satchain_paths.tsv')
ap.add_argument('--out', help='output folder; default: <project>/extras/asm_repair (results never go into code/)')
ap.add_argument('--style', help='optional folder holding house_xlsx_style.py; default: the xlsx_style line of satchain_paths.tsv; without it tsv only')
ap.add_argument('--project', help='project folder; default: the folder that holds code/')
a = ap.parse_args()
# AUTOMATIC (2026-11-17, author: "it should be automatic, people will not write many arguments"): with no argument everything is found
# in the project folder (the folder that holds code/): the newest strand-switch folder, the newest loci.tsv, and the paths that cannot
# be guessed (assembly-gap BED per genome) from <project>/satchain_paths.tsv (two columns: key, value; keys gaps.<genome>, xlsx_style).
import glob
ROOT = a.project or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def newest(name, need=()):
    hits = [f for d in ('*', '*/*', '*/*/*') for f in glob.glob(os.path.join(ROOT, d, name)) if os.sep + 'code' + os.sep not in f]
    hits = [f for f in hits if all(c in open(f).readline().rstrip('\n').split('\t') for c in need)]
    return max(hits, key=os.path.getmtime) if hits else None
PATHS = dict(l.rstrip('\n').split('\t')[:2] for l in open(os.path.join(ROOT, 'satchain_paths.tsv')) if '\t' in l and not l.startswith('#')) if os.path.exists(os.path.join(ROOT, 'satchain_paths.tsv')) else {}
if not a.switches:
    f = newest('switch_summary.tsv', ('switch_id', 'assembly_or_real'))
    if not f: sys.exit('no strand-switch tables (switch_summary.tsv) found under ' + ROOT + ': run the strand-switch detector first, or give --switches')
    a.switches = os.path.dirname(f)
a.loci = a.loci or newest('loci.tsv', ('locus_id', 'dominant_family', 'candidate_centromere_array'))
a.gaps = a.gaps or [k[5:] + '=' + v for k, v in PATHS.items() if k.startswith('gaps.') and os.path.exists(v)]
a.out = a.out or os.path.join(ROOT, 'extras', 'asm_repair'); a.style = a.style or PATHS.get('xlsx_style')
print('strand switches:', a.switches); print('arrays:', a.loci or 'none found (no table of all gaps)'); print('assembly gaps:', ', '.join(a.gaps) or 'none given (no table of all gaps)')
P = a.switches; OUT = a.out; os.makedirs(OUT, exist_ok=True)
S = {r['switch_id']: r for r in csv.DictReader(open(f'{P}/switch_summary.tsv'), delimiter='\t')}; B = list(csv.DictReader(open(f'{P}/inverted_blocks.tsv'), delimiter='\t'))
yes = lambda v: 'yes' if v in ('1', 'yes', 'True') else 'no'
def at_gap(r): return r['distance_to_nearest_AGP_gap_bp'] not in ('', 'NA') and float(r['distance_to_nearest_AGP_gap_bp']) <= 200
def side(sid):
    r = S.get(sid)
    if not r: return 'array end', ''
    return ('assembly gap' if at_gap(r) else 'contig end in another assembly' if r['n_assemblies_with_contig_end'] not in ('', '0', 'NA') else r['class'].replace('_', ' ')), r['assembly_or_real']
frag = []
for b in B:
    l, rg = side(b['left_switch']), side(b['right_switch'])
    if not any(x[1] in ('likely assembly', 'undetermined') for x in (l, rg)): continue
    sw = [S[x] for x in (b['left_switch'], b['right_switch']) if x in S]
    frag.append(dict(flag='likely assembly' if 'likely assembly' in (l[1], rg[1]) else 'undetermined', genome=b['genome'], chrom=b['chrom'], fragment_start0=int(b['block_start0']), fragment_end=int(b['block_end']), fragment_kb=round(int(b['block_bp']) / 1e3, 1),
                     array=b['locus_id'], family=sw[0]['dominant_family'] if sw else '', candidate_centromere_array=yes(b['candidate_centromere_array']), left_boundary=l[0], right_boundary=rg[0],
                     arms_mirrored='; '.join(sorted({x['mirror_verdict'] for x in sw})), switch_ids='; '.join(x['switch_id'] for x in sw)))
frag.sort(key=lambda r: (r['flag'] != 'likely assembly', -r['fragment_kb']))
brk = [dict(flag=r['assembly_or_real'], genome=r['genome'], chrom=r['chrom'], breakpoint_start0=int(r['breakpoint_start0']), breakpoint_end=int(r['breakpoint_end']), array=r['locus_id'], family=r['dominant_family'],
            candidate_centromere_array=yes(r['candidate_centromere_array']), at_the_breakpoint=r['what_it_is'][:140], distance_to_assembly_gap_bp=r['distance_to_nearest_AGP_gap_bp'], other_assemblies_spanning=r['n_assemblies_spanning'],
            other_assemblies_ending_here=r['n_assemblies_with_contig_end'], arms_mirrored=r['mirror_verdict'], check_that_would_settle_it=r['check_that_would_settle_it'][:200], switch_id=r['switch_id'])
       for r in S.values() if at_gap(r) or r['assembly_or_real'] in ('likely assembly', 'undetermined')]
brk.sort(key=lambda r: (r['flag'] != 'likely assembly', r['genome'], r['chrom'], r['breakpoint_start0']))
# 2026-11-17 (author: "it should say: this contig looks reversed, this one looks good"): a plain call on every row, and a third table
# with EVERY assembly gap that lies inside a satellite array, including the ones where nothing is wrong.
CALL = {'likely assembly': 'looks reversed', 'undetermined': 'cannot tell', 'likely real': 'looks real'}
for r in frag: r['call'] = CALL[r['flag']] + (' (or a true palindrome)' if 'mirrored' in [x.strip() for x in r['arms_mirrored'].split(';')] and r['flag'] == 'likely assembly' else '')
for r in brk: r['call'] = CALL.get(r['flag'], r['flag'])
frag = [dict(call=r.pop('call'), **r) for r in frag]; brk = [dict(call=r.pop('call'), **r) for r in brk]
ARCH = a.loci; GAPS = dict(x.split('=', 1) for x in a.gaps)
scanned = {r['locus_id'] for r in csv.DictReader(open(f'{P}/locus_families.tsv'), delimiter='	')} if os.path.exists(f'{P}/locus_families.tsv') else set()
loci = collections.defaultdict(list)
for r in (csv.DictReader(open(ARCH), delimiter='	') if ARCH else []): loci[(r['genome'], r['chrom'])].append((int(r['start0']), int(r['end']), r['locus_id'], r['dominant_family'], yes(r['candidate_centromere_array'])))
gaps = []
for G in GAPS:
    for l in open(GAPS[G]):
        c, a_, b_ = l.split()[:3]; a_, b_ = int(a_), int(b_)
        if b_ <= a_: continue
        for s0, e0, lid, fam, cen in loci.get((G, c), []):
            if b_ > s0 and a_ < e0:
                near = [x for x in S.values() if x['locus_id'] == lid and at_gap(x) and abs(int(x['breakpoint_start0']) - a_) <= max(400, b_ - a_ + 400)]
                if lid not in scanned: call, why = 'not checked', 'array not scanned (unit of 60 bp or less, or no reference)'
                elif not near: call, why = 'looks good', 'same strand on both sides of the gap'
                else: call, why = CALL[near[0]['assembly_or_real']], 'strand changes at this gap: ' + near[0]['reason'][:160]
                gaps.append(dict(call=call, genome=G, chrom=c, gap_start0=a_, gap_end=b_, gap_bp=b_ - a_, array=lid, family=fam, candidate_centromere_array=cen, why=why, switch_id=near[0]['switch_id'] if near else ''))
gaps.sort(key=lambda r: ({'looks reversed': 0, 'cannot tell': 1, 'looks real': 2, 'looks good': 3, 'not checked': 4}[r['call']], r['genome'], r['chrom'], r['gap_start0']))
def wr(p, rows):
    with open(p, 'w', newline='\n', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(list(rows[0])); [w.writerow(list(r.values())) for r in rows]
wr(f'{OUT}/fragments_that_could_be_flipped.tsv', frag); wr(f'{OUT}/breakpoints_at_gaps_or_joins.tsv', brk)
if gaps: wr(f'{OUT}/assembly_gaps_in_arrays.tsv', gaps)
try:
    if not a.style: raise ImportError
    sys.path.insert(0, a.style); import house_xlsx_style as hx
    wb = hx.new_workbook(); hx.add_table_sheet(wb, 'Fragments', list(frag[0]), [list(r.values()) for r in frag]); hx.add_table_sheet(wb, 'Breakpoints', list(brk[0]), [list(r.values()) for r in brk])
    if gaps: hx.add_table_sheet(wb, 'All gaps in arrays', list(gaps[0]), [list(r.values()) for r in gaps])
    hx.save(wb, f'{OUT}/assembly_gaps_and_possible_flips.xlsx')
except ImportError: print('no --style folder: tsv only')
c = collections.Counter(r['call'] for r in frag); g = collections.Counter(r['call'] for r in gaps); print(f'{len(frag)} fragments ({dict(c)}); {len(brk)} breakpoints; {len(gaps)} assembly gaps inside arrays ({dict(g)}); written {OUT}')
# plain lines on the terminal (author: "it should say: this contig looks reversed, this one looks good")
for r in frag: print(f"  {r['call']:38s} {r['genome']} {r['chrom']}:{r['fragment_start0']:,}-{r['fragment_end']:,} ({r['fragment_kb']} kb, {r['family']})")
print(f"  looks good: {g.get('looks good', 0)} assembly gaps inside scanned arrays keep the same strand on both sides; not checked: {g.get('not checked', 0)}")
