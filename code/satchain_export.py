"""satchain_export.py (2026-11-19): "satchain.out", the satellite counterpart of the standard outputs of EDTA (TE library FASTA, genome
annotation, summary) and of the RepeatMasker .out: one tidy, documented set of files per genome so that work outside SatChain is easy,
in particular phylogenetic trees of satellite monomers at the three de novo levels (family / subfamily / letter) and across species.
It only READS the finished tables and repackages them; it never changes a definition (families, subfamilies, letters are de novo and
come from the definitions folder as they are). Opt-in: not run by the pipeline unless asked (SATCHAIN_EXPORT=1 in run_all_v49.sh).

Run with NO arguments (author's rule): the project root is the parent of this script's folder; it picks and prints
  definitions   newest <root>/denovo_final_v<NN> (v4.9 layout) else newest <root>/denovo_final_<YYYY-MM-DD> (v4.8 layout; folders with a
                suffix such as _17b / _test / _scratch are never auto-picked), genomes = its sub-folders holding families.tsv
  run folder    <root>/run: cat59/59_catalogue_<G>.tsv, runs_of_record/<G>/{runs_of_record,family_totals,chrom_totals}.tsv,
                library_pair_check/pairs_check.tsv (optional)
  step-03       <root>/out/fClaHyb_<G>_satellites and <root>/new03_<G> (03_monomer_copies.tsv, streamed; v4.9 also
                03_unit_reduction.tsv, optional)
  architecture  newest <root>/architecture_v<NN> else the architecture_* folder whose loci.tsv is newest (optional)
  output        <root>/satchain_out (never inside code/)
Every input can be overridden: --root --defs --run --arch --copies-dirs --out --genomes; see --help.

Writes, per genome G, into <out>/<G>/:
  library_family.fa / library_subfamily.fa / library_letter.fa   representative of each complex family / subfamily / letter
  library_simple_repeats.fa      simple-repeat families (<G>SatMicro_*, <G>SatLowC_*), family level only
     convention: every sequence of a family is on the strand and in the rotation (unit start) of the FAMILY REPRESENTATIVE as
     written in family_representatives.fa (the representative class consensus); subfamily and letter representatives are turned
     and rotated onto it (edlib, both strands, best start).
  satellites.gff3 / satellites.bed   one feature per run of record (family of record, subfamily + letter from the dominant class when
                                     its de novo family is the run family, strand relative to the family representative, copies,
                                     unit, kind, architecture class of the locus, higher-order (n-mer) flag where step 03 wrote one)
  copies.bed.gz                      (only with --copies-bed) one line per step-03 copy
  summary.tsv / summary.txt          per family and subfamily: bp, % of genome, runs, arrays, copies, unit, chromosomes, letters;
                                     totals by kind; check against runs_of_record/family_totals.tsv
  tree_sets/<level>/monomers.fa + tips.tsv   SAMPLED monomer copies, tip label
                                     >G|family|subfamily|letter|array|chrom|start0|strand (start0 = 0-based genomic start of the copy,
                                     strand = genomic strand on which the copy reads like the family representative)
     sampling per group (family / subfamily / letter): complete copies, step-03 identity >= --min-identity (85), up to --per-group (50)
     copies spread over the arrays (arrays shuffled with the seed, then round-robin one copy per array, then a random choice inside each
     array, seed --seed 1); every copy rotated onto the family representative and on its strand. The subfamily set holds only families
     with >= 2 subfamilies and the letter set only families with >= 2 letters (otherwise they repeat the family set; --all-groups
     writes all). Simple-repeat families are left out (--include-simple keeps them).
and, for --pair A B (default: all genomes found, first two), into <out>/cross_species/<A>_<B>/:
  homologous_families.tsv            A-B family pairs: circular identity of the family representatives (k-mer prefilter, then
                                     satutils.seq.circular_identity, both strands, all rotations); homologous when identity >= the higher
                                     of the two families' own family thresholds (families.tsv family_threshold: the chance-adjusted cut,
                                     75 % for long units), plus reciprocal-best flag and the verdict of run/library_pair_check when that
                                     pair was checked; simple repeats: same canonical motif
  <set>/monomers.fa + tips.tsv       one set per connected group of homologous complex families (e.g. GarSat49+MacSat20001+MacSat20002):
                                     both species' sampled copies (subfamily-level samples = up to --per-group per subfamily) on the
                                     strand / rotation of the first family's representative (the A-genome family)
and <out>/MANIFEST.tsv, <out>/README.md, <out>/trees_howto.md (MAFFT / IQ-TREE / FastTree commands, colouring tips from tips.tsv).
Nothing is aligned and no tree is built here.

usage: python -E -P code/satchain_export.py [--families GarSat03 MacSat03] [--pair Gar Mac] [--per-group 50] [--copies-bed] [...]
"""
import sys, os, re, csv, gzip, time, random, bisect, argparse, collections, statistics, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import edlib
from satutils import seq as S, io as IO
csv.field_size_limit(1 << 30)
LEVELS = ('family', 'subfamily', 'letter')
T0 = time.time()


def say(*a):
    print(f'[{time.time() - T0:6.0f} s]', *a, flush=True)


def rd(p):
    return list(csv.DictReader(open(p, newline=''), delimiter='\t')) if p and os.path.exists(p) else []


def fnum(x, d=None):
    try: return float(x)
    except (TypeError, ValueError): return d


# ----------------------------------------------------------------------------------------------------------------- discovery
def pick_defs(root):
    dd = [d for d in os.listdir(root) if os.path.isdir(os.path.join(root, d))]
    for pat in (r'denovo_final_v\d+$', r'denovo_final_\d{4}-\d{2}-\d{2}$'):
        c = sorted(d for d in dd if re.match(pat, d) and any(os.path.exists(os.path.join(root, d, g, 'families.tsv')) for g in os.listdir(os.path.join(root, d)) if os.path.isdir(os.path.join(root, d, g))))
        if c: return os.path.join(root, c[-1]), [d for d in dd if d.startswith('denovo_final') and d != c[-1]]
    return None, []


def pick_arch(root):
    dd = [d for d in os.listdir(root) if d.startswith('architecture') and os.path.exists(os.path.join(root, d, 'loci.tsv'))]
    v = sorted(d for d in dd if re.match(r'architecture_v\d+$', d))
    if v: return os.path.join(root, v[-1])
    if dd: return os.path.join(root, max(dd, key=lambda d: os.path.getmtime(os.path.join(root, d, 'loci.tsv'))))
    return None


def version_of(root):
    m = re.search(r'satchain_(v\d+\.\d+)', os.path.basename(os.path.normpath(root)))
    return os.environ.get('SATCHAIN_VERSION') or (m.group(1) if m else 'unknown')


# ----------------------------------------------------------------------------------------------------------------- sequences
def orient(ref, s):
    """(sign, s on the strand and rotation of ref, identity %) - same rule as satutils.seq.rotate_onto, plus the strand it chose"""
    best = None; L = min(len(ref), len(s))
    for sign, t in ((1, s), (-1, S.rc(s))):
        a = edlib.align(ref[:L], t + t, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], sign, t, a['locations'][0][0] % len(t))
    if best is None: return 1, s, 0.0
    ed, sign, t, k = best
    return sign, t[k:] + t[:k], round(100 * (1 - ed / max(1, L)), 1)


def wrap(s, w=80):
    return '\n'.join(s[i:i + w] for i in range(0, len(s), w))


def canon_motif(m):
    m = m.upper(); c = [m[i:] + m[:i] for i in range(len(m))]; r = S.rc(m); c += [r[i:] + r[:i] for i in range(len(r))]
    return min(c) if m else ''


def kmers(s, k=8):
    d = s + s[:k - 1]; out = set()
    for i in range(len(s)):
        x = d[i:i + k]
        if len(x) == k and 'N' not in x: out.add(min(x, S.rc(x)))
    return out


# ----------------------------------------------------------------------------------------------------------------- per genome
class Genome:
    def __init__(self, G, a, root):
        self.G = G; D = os.path.join(a.defs, G); self.D = D
        self.fam = {r['family']: r for r in rd(os.path.join(D, 'families.tsv'))}
        self.sub = {r['subfamily']: r for r in rd(os.path.join(D, 'subfamilies.tsv'))}
        self.let = {r['letter']: r for r in rd(os.path.join(D, 'letters.tsv'))}
        self.cls = {}
        for r in rd(os.path.join(D, 'classes_families.tsv')):
            if r['family'] in self.fam: self.cls[(r['array_id'], r['monomer_class'])] = (r['family'], r.get('subfamily') or '', r.get('letter') or '')
        self.cseq = {}
        with open(os.path.join(D, 'support.tsv'), newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if (r['array_id'], r['monomer_class']) in self.cls: self.cseq[(r['array_id'], r['monomer_class'])] = r['sequence'].upper()
        self.rep = IO.read_fasta(os.path.join(D, 'family_representatives.fa'))
        self.lbook = IO.read_fasta(os.path.join(D, 'letters_book.fa'))
        self.simple = {f for f, r in self.fam.items() if r['sequence_type'] != 'complex'}
        self.var = {(r['chrom'], r['start0']): r['variant'] for r in rd(os.path.join(D, 'copy_variants.tsv'))}
        self.sources = {'definitions': D}
        rr = os.path.join(a.run, 'runs_of_record', G)
        self.runs = rd(os.path.join(rr, 'runs_of_record.tsv')); self.sources['runs'] = os.path.join(rr, 'runs_of_record.tsv')
        catp = os.path.join(a.run, 'cat59', f'59_catalogue_{G}.tsv'); self.cat = {r['run_id']: r for r in rd(catp)}; self.sources['catalogue'] = catp
        self.ftot = {}                                                  # family_totals.tsv has one row per (family, unit_class): summed
        for r in rd(os.path.join(rr, 'family_totals.tsv')):
            e = self.ftot.setdefault(r['family'], {'S1_bp': 0, 'S2_bp': 0})
            e['S1_bp'] += int(r['S1_bp']); e['S2_bp'] += int(r['S2_bp'])
        self.chroms = [(r['chrom'], int(r['chrom_bp'])) for r in rd(os.path.join(rr, 'chrom_totals.tsv'))]
        self.genome_bp = sum(b for _, b in self.chroms)
        self.copy_tables = []
        dirs = a.copies_dirs or [os.path.join(root, 'out', f'fClaHyb_{G}_satellites'), os.path.join(root, f'new03_{G}')]
        for d in dirs:
            d = d.replace('{G}', G)
            if os.path.exists(os.path.join(d, '03_monomer_copies.tsv')): self.copy_tables.append(os.path.join(d, '03_monomer_copies.tsv'))
        self.hor = {}                                                   # (array, sub-unit class) -> (n, label, parent)
        for t in self.copy_tables:
            for r in rd(os.path.join(os.path.dirname(t), '03_unit_reduction.tsv')):
                if r.get('decision') != 'applied': continue
                for c in (r.get('subunit_classes') or '').split(','):
                    c = c.split('>')[-1].strip()
                    if c: self.hor[(r['array_id'], c)] = (r.get('n_subunits', ''), r.get('unit_label', ''), r.get('parent_class', ''))
        self.loci = collections.defaultdict(list)
        if a.arch:
            for r in rd(os.path.join(a.arch, 'loci.tsv')):
                if r['genome'] == G: self.loci[r['chrom']].append((int(r['start0']), int(r['end']), r))
            for c in self.loci: self.loci[c].sort(key=lambda x: x[0])
        self._lst = {c: [x[0] for x in v] for c, v in self.loci.items()}
        self._csign = {}

    def locus(self, chrom, a, b):
        v = self.loci.get(chrom)
        if not v: return None
        i = bisect.bisect_right(self._lst[chrom], b) - 1; best = None; bo = 0
        for j in range(max(0, i - 3), min(len(v), i + 2)):
            o = min(b, v[j][1]) - max(a, v[j][0])
            if o > bo: bo = o; best = v[j][2]
        return best

    def class_sign(self, k):
        """+1 / -1: the class consensus reads on the strand of its family representative (cached)"""
        if k not in self._csign:
            f = self.cls.get(k, ('',))[0]; s = self.cseq.get(k); r = self.rep.get(f)
            self._csign[k] = orient(r, s)[0] if s and r and f not in self.simple else 0
        return self._csign[k]

    def hor_of(self, array, cls, catrow=None):
        if catrow and catrow.get('hor_n') not in (None, '', '1') and catrow.get('hor_label') not in (None, '', 'none'):
            return f"{catrow['hor_n']}-mer:{catrow['hor_label']}"
        h = self.hor.get((array, cls))
        if h: return f'{h[0]}-mer:{h[1]}' if h[1] else f'{h[0]}-mer'
        if re.search(r's\d+$', cls or ''): return 'subunit'
        return 'none' if self.hor or self.v49 else 'NA'


# ----------------------------------------------------------------------------------------------------------------- 1 libraries
def write_libraries(g, od, man):
    lib = {lv: [] for lv in LEVELS}; simp = []
    fams = sorted(g.fam, key=lambda f: -fnum(g.fam[f]['confident_bp'], 0))
    runbp = collections.Counter(); runarr = collections.defaultdict(set)
    for r in g.runs: runbp[r['family']] += int(r['run_bp']); runarr[r['family']].add(r['array_id'])
    for f in fams:
        F = g.fam[f]; rep = g.rep.get(f)
        if not rep: continue
        h = f"level=family family={f} unit_bp={len(rep)} bp_in_genome={runbp.get(f, 0)} confident_bp={F['confident_bp']} n_arrays={len(runarr.get(f, ())) or F['n_arrays']} n_subfamilies={F['n_subfamilies']} n_letters={F['n_letters']} status={F['status'].replace(' ', '_')} representative={F['representative']}"
        if f in g.simple: simp.append((f, h.replace('level=family', 'level=family kind=simple_repeat'), rep)); continue
        lib['family'].append((f, h, rep))
    subbp = collections.Counter(); letbp = collections.Counter()
    for r in g.runs:
        k = (r['array_id'], g.cat.get(r['run_id'], {}).get('dominant_class', '')); c = g.cls.get(k)
        if c and c[0] == r['family']: subbp[c[1]] += int(r['run_bp']); letbp[c[2]] += int(r['run_bp'])
    for s in sorted(g.sub, key=lambda x: -fnum(g.sub[x]['confident_bp'], 0)):
        R = g.sub[s]; f = R['family']
        if f in g.simple or f not in g.rep: continue
        a, c = R['representative'].split('|'); sq = g.cseq.get((a, c))
        if not sq: continue
        sign, sq, idn = orient(g.rep[f], sq)
        lib['subfamily'].append((s, f"level=subfamily family={f} subfamily={s} unit_bp={len(sq)} bp_in_genome={subbp.get(s, 0)} confident_bp={R['confident_bp']} n_arrays={R['n_arrays']} n_letters={R['n_letters']} identity_to_family_rep={idn} representative={R['representative']}", sq))
    for l in sorted(g.let, key=lambda x: -fnum(g.let[x]['confident_bp'], 0)):
        R = g.let[l]; f = R['family']
        if f in g.simple or f not in g.rep: continue
        sq = g.lbook.get(l)
        if not sq:
            a, c = R['representative'].split('|'); sq = g.cseq.get((a, c))
        if not sq: continue
        sign, sq, idn = orient(g.rep[f], sq)
        lib['letter'].append((l, f"level=letter family={f} subfamily={R['subfamily']} letter={l} unit_bp={len(sq)} bp_in_genome={letbp.get(l, 0)} confident_bp={R['confident_bp']} n_arrays={R['n_arrays']} identity_to_family_rep={idn} representative={R['representative']}", sq))
    for lv in LEVELS:
        p = os.path.join(od, f'library_{lv}.fa')
        with open(p, 'w', newline='\n') as fh:
            for n, h, s in lib[lv]: fh.write(f'>{n} {h}\n{wrap(s)}\n')
        man.append((p, g.G, lv, len(lib[lv]), f'{lv} library: one representative per complex {lv} (strand + rotation of the family representative)', 'families/subfamilies/letters.tsv, family_representatives.fa, letters_book.fa, support.tsv, runs_of_record.tsv'))
    p = os.path.join(od, 'library_simple_repeats.fa')
    with open(p, 'w', newline='\n') as fh:
        for n, h, s in simp: fh.write(f'>{n} {h}\n{wrap(s)}\n')
    man.append((p, g.G, 'family', len(simp), 'simple-repeat families (micro / low complexity), family representative', 'families.tsv, family_representatives.fa'))
    say(g.G, 'libraries', {lv: len(v) for lv, v in lib.items()}, 'simple', len(simp))


# ----------------------------------------------------------------------------------------------------------------- 2 annotation
def run_kind(g, r, c):
    ec = (c.get('element_class') or r.get('element_class') or '')
    if ec.startswith('gene_array') or r.get('unit_class') == 'gene_array': return 'gene array'
    if ec.startswith('unresolved') or r.get('unit_class') == 'unresolved': return 'unresolved'
    f = r['family']
    if f in g.simple or 'SatMicro_' in f or 'SatLowC_' in f: return 'simple repeat'
    if r.get('unit_class') == 'mini': return 'minisatellite'
    return 'satellite'


def gff_esc(v):
    return str(v).replace('%', '%25').replace(';', '%3B').replace('=', '%3D').replace(',', '%2C').replace('&', '%26').replace('\t', '%09')


SO = {'satellite': 'satellite_DNA', 'minisatellite': 'minisatellite', 'simple repeat': 'microsatellite', 'gene array': 'tandem_repeat', 'unresolved': 'tandem_repeat'}


def annotate_runs(g):
    out = []
    for r in g.runs:
        c = g.cat.get(r['run_id'], {}); dc = c.get('dominant_class', ''); k = (r['array_id'], dc); d = g.cls.get(k)
        sub, let = (d[1], d[2]) if d and d[0] == r['family'] else ('NA', 'NA')
        sign = g.class_sign(k) if d and d[0] == r['family'] else 0; rf = fnum(c.get('reverse_fraction'))
        strand = '.' if sign == 0 or rf is None else ('+' if (rf < 0.5) == (sign == 1) else '-')
        a, b = int(r['start0']), int(r['end']); L = g.locus(r['chrom'], a, b)
        out.append(dict(chrom=r['chrom'], start0=a, end=b, run_id=r['run_id'], strand=strand, family=r['family'], subfamily=sub, letter=let,
                        kind=run_kind(g, r, c), element_class=c.get('element_class') or r.get('element_class', ''), unit_bp=r['unit_bp'],
                        copies=r['copies'], mean_identity=c.get('mean_identity_conf', 'NA'), tier=r.get('tier', ''), family_tier=r.get('family_tier', ''),
                        array_id=r['array_id'], dominant_class=dc or 'NA', locus_id=L['locus_id'] if L else 'NA',
                        architecture_class=L['arch_class'] if L else 'NA', architecture_class_name=L['class_name'] if L else 'NA',
                        candidate_centromere_array=('yes' if L['candidate_centromere_array'] == '1' else 'no') if L else 'NA',
                        in_candidate_region=('yes' if L['in_candidate_centromere_interval'] == '1' else 'no') if L else 'NA',
                        cen_candidate_ror=r.get('cen_candidate_ror', ''), higher_order=g.hor_of(r['array_id'], dc, c), run_bp=int(r['run_bp'])))
    return out


def write_annotation(g, ann, od, man, version):
    p = os.path.join(od, 'satellites.gff3')
    with open(p, 'w', newline='\n') as fh:
        fh.write(f'##gff-version 3\n#satchain.out {version} genome {g.G}; one feature per run of record; strand = relative to the family representative (library_family.fa); "." = unknown or simple repeat\n')
        for c, n in g.chroms: fh.write(f'##sequence-region {c} 1 {n}\n')
        keys = ['family', 'subfamily', 'letter', 'kind', 'element_class', 'unit_bp', 'copies', 'mean_identity', 'tier', 'family_tier', 'array_id', 'dominant_class', 'locus_id', 'architecture_class', 'architecture_class_name', 'candidate_centromere_array', 'in_candidate_region', 'cen_candidate_ror', 'higher_order']
        for x in ann:
            at = f"ID={gff_esc(x['run_id'])};Name={gff_esc(x['family'])};" + ';'.join(f'{k}={gff_esc(x[k])}' for k in keys if x[k] not in ('', None))
            fh.write(f"{x['chrom']}\tSatChain\t{SO[x['kind']]}\t{x['start0'] + 1}\t{x['end']}\t{x['mean_identity'] if fnum(x['mean_identity']) is not None else '.'}\t{x['strand']}\t.\t{at}\n")
    man.append((p, g.G, 'run', len(ann), 'GFF3, one feature per run of record (type: satellite_DNA / minisatellite / microsatellite / tandem_repeat for gene arrays and unresolved)', 'runs_of_record.tsv, 59_catalogue, classes_families.tsv, loci.tsv'))
    p = os.path.join(od, 'satellites.bed'); cols = ['family', 'subfamily', 'letter', 'kind', 'unit_bp', 'copies', 'mean_identity', 'array_id', 'dominant_class', 'locus_id', 'architecture_class', 'architecture_class_name', 'candidate_centromere_array', 'in_candidate_region', 'higher_order']
    with open(p, 'w', newline='\n') as fh:
        fh.write('#chrom\tstart0\tend\trun_id\tscore\tstrand\t' + '\t'.join(cols) + '\n')
        for x in ann:
            sc = min(1000, int(round(10 * fnum(x['mean_identity'], 0))))
            fh.write(f"{x['chrom']}\t{x['start0']}\t{x['end']}\t{x['run_id']}\t{sc}\t{x['strand']}\t" + '\t'.join(str(x[k]) for k in cols) + '\n')
    man.append((p, g.G, 'run', len(ann), 'BED6+15 (score = 10 x mean copy identity), same runs as the GFF3', 'as satellites.gff3'))


def write_copies_bed(g, od, man, fams):
    p = os.path.join(od, 'copies.bed.gz'); n = 0
    with gzip.open(p, 'wt', newline='\n') as fh:
        fh.write('#chrom\tstart0\tend\tcopy\tscore\tstrand_vs_family_rep\tfamily\tsubfamily\tletter\tarray_id\tmonomer_class\tidentity\tcomplete\n')
        for d in IO.stream_copies(g.copy_tables, min_identity=0.0, complete_only=False):
            k = (d['array_id'], d['monomer_class']); c = g.cls.get(k)
            if fams and (not c or c[0] not in fams): continue
            sg = g.class_sign(k) if c else 0; st = '.' if sg == 0 else (d['strand'] if sg == 1 else {'+': '-', '-': '+'}.get(d['strand'], '.'))
            fh.write(f"{d['chrom']}\t{d['start0']}\t{d['end']}\t{d['array_id']}:{d['monomer_class']}\t{min(1000, int(10 * d['identity']))}\t{st}\t{c[0] if c else 'unsupported'}\t{c[1] if c else 'NA'}\t{c[2] if c else 'NA'}\t{d['array_id']}\t{d['monomer_class']}\t{d['identity']}\t{'yes' if d['complete'] else 'no'}\n"); n += 1
    man.append((p, g.G, 'copy', n, 'every step-03 monomer copy (opt-in --copies-bed)', ', '.join(g.copy_tables)))
    say(g.G, 'copies.bed.gz', n)


# ----------------------------------------------------------------------------------------------------------------- 3 summary
def write_summary(g, ann, od, man, version, a):
    gb = g.genome_bp or 1; fams = collections.defaultdict(lambda: dict(bp=0, runs=0, arrays=set(), copies=0, units=[], chroms=collections.Counter(), kinds=collections.Counter(), letters=set(), subs=set()))
    subs = collections.defaultdict(lambda: dict(bp=0, runs=0, arrays=set(), copies=0, units=[], chroms=collections.Counter(), kinds=collections.Counter(), letters=set(), subs=set()))
    kinds = collections.defaultdict(lambda: dict(bp=0, runs=0, fams=set()))
    for x in ann:
        for key, D in ((x['family'], fams), (x['subfamily'] if x['subfamily'] != 'NA' else None, subs)):
            if key is None: continue
            e = D[key]; e['bp'] += x['run_bp']; e['runs'] += 1; e['arrays'].add(x['array_id']); e['copies'] += int(fnum(x['copies'], 0)); e['units'].append(fnum(x['unit_bp'], 0))
            e['chroms'][x['chrom']] += x['run_bp']; e['kinds'][x['kind']] += x['run_bp']
            if x['letter'] != 'NA': e['letters'].add(x['letter'])
        K = kinds[x['kind']]; K['bp'] += x['run_bp']; K['runs'] += 1; K['fams'].add(x['family'])
    rows = []; mism = []
    order = sorted(set(fams) | set(g.fam), key=lambda f: (-fams[f]['bp'] if f in fams else 0, -fnum(g.fam.get(f, {}).get('confident_bp'), 0), f))
    for f in order:
        e = fams[f] if f in fams else None; F = g.fam.get(f, {})
        kind = e['kinds'].most_common(1)[0][0] if e else ('simple repeat' if f in g.simple else 'no run of record')
        ft = g.ftot.get(f); chk = int(ft['S1_bp']) + int(ft['S2_bp']) if ft else ''
        ok = 'NA' if ft is None else ('yes' if e and chk == e['bp'] else 'no')
        if ok == 'no': mism.append((f, e['bp'] if e else 0, chk))
        nl = [l for l in g.let if g.let[l]['family'] == f]
        rows.append(dict(level='family', name=f, family=f, kind=kind, run_bp=e['bp'] if e else 0, pct_genome=round(100 * (e['bp'] if e else 0) / gb, 4),
                         n_runs=e['runs'] if e else 0, n_arrays=len(e['arrays']) if e else 0, n_copies=e['copies'] if e else 0,
                         unit_bp_median=int(statistics.median(e['units'])) if e else '', rep_unit_bp=len(g.rep.get(f, '')) or '',
                         n_chromosomes=len(e['chroms']) if e else 0, chromosomes=','.join(c for c, _ in e['chroms'].most_common()) if e else '',
                         n_subfamilies=F.get('n_subfamilies', ''), n_letters=F.get('n_letters', ''), letters=','.join(sorted(nl)),
                         confident_bp_definitions=F.get('confident_bp', ''), status=F.get('status', 'not in definitions'), family_totals_bp=chk, check_matches_family_totals=ok))
        for s in sorted(x for x in g.sub if g.sub[x]['family'] == f):
            e2 = subs.get(s); R = g.sub[s]
            rows.append(dict(level='subfamily', name=s, family=f, kind=kind, run_bp=e2['bp'] if e2 else 0, pct_genome=round(100 * (e2['bp'] if e2 else 0) / gb, 4),
                             n_runs=e2['runs'] if e2 else 0, n_arrays=len(e2['arrays']) if e2 else 0, n_copies=e2['copies'] if e2 else 0,
                             unit_bp_median=int(statistics.median(e2['units'])) if e2 else '', rep_unit_bp=R.get('rep_length_bp', ''),
                             n_chromosomes=len(e2['chroms']) if e2 else 0, chromosomes=','.join(c for c, _ in e2['chroms'].most_common()) if e2 else '',
                             n_subfamilies='', n_letters=R.get('n_letters', ''), letters=','.join(sorted(l for l in g.let if g.let[l]['subfamily'] == s)),
                             confident_bp_definitions=R.get('confident_bp', ''), status='', family_totals_bp='', check_matches_family_totals=''))
    tot = sum(K['bp'] for K in kinds.values())
    for k in ('satellite', 'minisatellite', 'simple repeat', 'gene array', 'unresolved'):
        K = kinds.get(k, dict(bp=0, runs=0, fams=set()))
        rows.append(dict(level='total', name=k, family='', kind=k, run_bp=K['bp'], pct_genome=round(100 * K['bp'] / gb, 4), n_runs=K['runs'], n_arrays='', n_copies='', unit_bp_median='', rep_unit_bp='',
                         n_chromosomes='', chromosomes='', n_subfamilies='', n_letters='', letters='', confident_bp_definitions='', status=f"{len(K['fams'])} families", family_totals_bp='', check_matches_family_totals=''))
    rows.append(dict(level='total', name='all tandem repeats', family='', kind='all', run_bp=tot, pct_genome=round(100 * tot / gb, 4), n_runs=len(ann), n_arrays='', n_copies='', unit_bp_median='', rep_unit_bp='', n_chromosomes='', chromosomes='', n_subfamilies='', n_letters='', letters='', confident_bp_definitions='', status=f'genome = {gb} bp (chromosomes in chrom_totals.tsv)', family_totals_bp='', check_matches_family_totals=''))
    p = os.path.join(od, 'summary.tsv'); IO.write_table(p, rows); man.append((p, g.G, 'family+subfamily', len(rows), 'per family and subfamily: bp of runs of record, % genome, runs, arrays, copies, unit, chromosomes, letters; totals by kind', 'runs_of_record.tsv, family_totals.tsv, chrom_totals.tsv, 59_catalogue, families/subfamilies/letters.tsv'))
    ft_sum = sum(int(r['S1_bp']) + int(r['S2_bp']) for r in g.ftot.values())
    L = [f'satchain.out summary  genome {g.G}  SatChain {version}  written {datetime.datetime.now():%Y-%m-%d %H:%M}',
         f'definitions folder: {g.D}', f'runs of record: {g.sources["runs"]}', f'catalogue: {g.sources["catalogue"]}', f'architecture: {a.arch or "none"}',
         f'genome size used for %: {gb:,} bp (sum of chrom_bp in chrom_totals.tsv: assembled chromosomes only)', '',
         f'{"kind":<16}{"Mb":>9}{"% genome":>10}{"runs":>7}{"families":>10}']
    for k in ('satellite', 'minisatellite', 'simple repeat', 'gene array', 'unresolved'):
        K = kinds.get(k, dict(bp=0, runs=0, fams=set())); L.append(f'{k:<16}{K["bp"] / 1e6:>9.2f}{100 * K["bp"] / gb:>10.2f}{K["runs"]:>7}{len(K["fams"]):>10}')
    L.append(f'{"all":<16}{tot / 1e6:>9.2f}{100 * tot / gb:>10.2f}{len(ann):>7}{len(fams):>10}')
    L += ['', 'kinds: satellite = unit >= 100 bp (unit_class satellite), minisatellite = unit 7-99 bp (unit_class mini), simple repeat = de novo simple-repeat families',
          '       (<G>SatMicro_*, <G>SatLowC_*), gene array / unresolved = element_class of the catalogue. A run counts once, under its own kind.',
          f'de novo definitions: {len(g.fam)} families ({len(g.simple)} simple repeat), {len(g.sub)} subfamilies, {len(g.let)} letters; {len(fams)} families carry runs of record',
          f'check against runs_of_record/family_totals.tsv (S1_bp + S2_bp): total {ft_sum:,} bp vs {tot:,} bp here; families that differ: {len(mism)}']
    for f, x, y in mism[:20]: L.append(f'   {f}: here {x} bp, family_totals {y} bp')
    sub_cov = sum(x['run_bp'] for x in ann if x['subfamily'] != 'NA')
    L += [f'subfamily / letter of a run = those of its dominant class when the de novo family of that class is the run family: {sub_cov / max(1, tot):.1%} of run bp; the rest = NA',
          '', 'top 25 families by bp:']
    for r in [r for r in rows if r['level'] == 'family'][:25]:
        L.append(f"   {r['name']:<16}{r['kind']:<15}{r['run_bp'] / 1e6:>8.3f} Mb {r['pct_genome']:>7.3f} %  runs {r['n_runs']:<5} arrays {r['n_arrays']:<4} unit {r['unit_bp_median']:<6} subfam {r['n_subfamilies']:<3} letters {r['n_letters']}")
    p = os.path.join(od, 'summary.txt'); open(p, 'w', newline='\n').write('\n'.join(L) + '\n'); man.append((p, g.G, '', len(L), 'readable summary (like the EDTA summary)', 'summary.tsv'))
    say(g.G, f'summary: {tot / 1e6:.2f} Mb in {len(ann)} runs; family_totals check {len(mism)} families differ ({ft_sum:,} vs {tot:,} bp)')
    return mism, ft_sum, tot


# ----------------------------------------------------------------------------------------------------------------- 4 tree sets
def sample(g, a, fams):
    """two passes over the step-03 copies: count eligible copies per (level, group, array), then take the chosen ones"""
    keep = lambda arr, cl: (arr, cl) in g.cls and g.cls[(arr, cl)][0] in fams
    cnt = collections.Counter()
    for d in IO.stream_copies(g.copy_tables, keep=keep, min_identity=a.min_identity, complete_only=True):
        f, s, l = g.cls[(d['array_id'], d['monomer_class'])]
        for lv, grp in zip(LEVELS, (f, s, l)): cnt[(lv, grp, d['array_id'])] += 1
    say(g.G, f'pass 1: {sum(v for k, v in cnt.items() if k[0] == "family"):,} eligible copies in {len(fams)} families')
    per = collections.defaultdict(dict)
    for (lv, grp, arr), n in cnt.items(): per[(lv, grp)][arr] = n
    chosen = {}
    for (lv, grp), arrs in per.items():
        rng = random.Random(f'{a.seed}|{g.G}|{lv}|{grp}'); order = sorted(arrs); rng.shuffle(order); q = dict.fromkeys(order, 0); left = a.per_group
        while left > 0:
            moved = False
            for arr in order:
                if q[arr] < arrs[arr]: q[arr] += 1; left -= 1; moved = True
                if left == 0: break
            if not moved: break
        for arr, k in q.items():
            if k: chosen[(lv, grp, arr)] = set(random.Random(f'{a.seed}|{g.G}|{lv}|{grp}|{arr}').sample(range(arrs[arr]), k))
    idx = collections.Counter(); picked = {}; members = {lv: [] for lv in LEVELS}
    for d in IO.stream_copies(g.copy_tables, keep=keep, min_identity=a.min_identity, complete_only=True):
        f, s, l = g.cls[(d['array_id'], d['monomer_class'])]
        for lv, grp in zip(LEVELS, (f, s, l)):
            k = (lv, grp, d['array_id']); i = idx[k]; idx[k] += 1
            if k in chosen and i in chosen[k]:
                key = (d['chrom'], d['start0'])
                if key not in picked: picked[key] = dict(d, family=f, subfamily=s, letter=l)
                members[lv].append(key)
    for key, d in picked.items():
        sign, sq, idn = orient(g.rep[d['family']], d['sequence']); d['seq_out'] = sq; d['identity_to_family_rep'] = idn
        d['strand_out'] = d['strand'] if sign == 1 else {'+': '-', '-': '+'}.get(d['strand'], '.')
        L = g.locus(d['chrom'], d['start0'], d['end'])
        d['arch'] = L['arch_class'] if L else 'NA'; d['arch_name'] = L['class_name'] if L else 'NA'; d['locus'] = L['locus_id'] if L else 'NA'
        d['cand'] = ('yes' if L['candidate_centromere_array'] == '1' or L['in_candidate_centromere_interval'] == '1' else 'no') if L else 'NA'
        d['hor'] = g.hor_of(d['array_id'], d['monomer_class'])
        d['label'] = f"{g.G}|{d['family']}|{d['subfamily']}|{d['letter']}|{d['array_id']}|{d['chrom']}|{d['start0']}|{d['strand_out']}"
    say(g.G, f'pass 2: {len(picked):,} distinct copies sampled and rotated onto their family representative')
    return picked, members


TIP_COLS = ['tip_label', 'species', 'family', 'subfamily', 'letter', 'variant', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'strand',
            'copy_length_bp', 'identity_to_class', 'identity_to_family_rep', 'locus_id', 'architecture_class', 'architecture_class_name',
            'candidate_region', 'higher_order']


def tip_row(g, d):
    return [d['label'], g.G, d['family'], d['subfamily'], d['letter'], g.var.get((d['chrom'], str(d['start0'])), 'NA'), d['array_id'], d['monomer_class'],
            d['chrom'], d['start0'], d['end'], d['strand_out'], len(d['seq_out']), d['identity'], d['identity_to_family_rep'], d['locus'], d['arch'],
            d['arch_name'], d['cand'], d['hor']]


def write_set(p_dir, items, man, genome, level, desc, src):
    """items = [(g, d, seq)] -> monomers.fa + tips.tsv"""
    os.makedirs(p_dir, exist_ok=True); fa = os.path.join(p_dir, 'monomers.fa'); tp = os.path.join(p_dir, 'tips.tsv')
    with open(fa, 'w', newline='\n') as f1, open(tp, 'w', newline='\n') as f2:
        f2.write('\t'.join(TIP_COLS) + '\n')
        for g, d, sq in items:
            f1.write(f">{d['label']}\n{wrap(sq)}\n"); f2.write('\t'.join(str(x) for x in tip_row(g, d)) + '\n')
    man.append((fa, genome, level, len(items), desc, src)); man.append((tp, genome, level, len(items), 'one row per sequence of monomers.fa (same order, tip_label = FASTA header)', src))


def write_tree_sets(g, picked, members, od, man, a):
    src = ', '.join(g.copy_tables) + ', classes_families.tsv, family_representatives.fa, copy_variants.tsv, loci.tsv'
    out = {}
    for lv in LEVELS:
        keys = members[lv]
        if lv != 'family' and not a.all_groups:
            col = 'n_subfamilies' if lv == 'subfamily' else 'n_letters'
            keys = [k for k in keys if int(fnum(g.fam[picked[k]['family']][col], 1)) >= 2]
        keys = sorted(set(keys), key=lambda k: (picked[k]['family'], picked[k]['subfamily'], picked[k]['letter'], k))
        write_set(os.path.join(od, 'tree_sets', lv), [(g, picked[k], picked[k]['seq_out']) for k in keys], man, g.G, lv,
                  f'sampled monomer copies, up to {a.per_group} per {lv} spread over arrays, on the family representative strand/rotation', src)
        out[lv] = len(keys)
    say(g.G, 'tree sets', out)
    return out


# ----------------------------------------------------------------------------------------------------------------- homology
def homology(A, B, run):
    """A-B family pairs from the family representatives (+ verdicts of run/library_pair_check when present)"""
    chk = {}
    for r in rd(os.path.join(run, 'library_pair_check', 'pairs_check.tsv')): chk[frozenset((r['A'], r['B']))] = r['verdict']
    cA = [f for f in A.fam if f not in A.simple and f in A.rep]; cB = [f for f in B.fam if f not in B.simple and f in B.rep]
    kB = {f: kmers(B.rep[f]) for f in cB}; idx = collections.defaultdict(list)
    for f, ks in kB.items():
        for x in ks: idx[x].append(f)
    cap = max(50, len(cB) // 20); pairs = {}
    def thr(G, f): return fnum(G.fam[f].get('family_threshold'), 75.0)
    def test(fa, fb):
        k = (fa, fb)
        if k not in pairs:
            pairs[k] = S.circular_identity(A.rep[fa], B.rep[fb], floor=50.0)
        return pairs[k]
    for fa in cA:
        ka = kmers(A.rep[fa]); c = collections.Counter()
        for x in ka:
            h = idx.get(x)
            if h and len(h) <= cap: c.update(h)
        for fb, n in sorted(c.items(), key=lambda x: (-x[1], x[0]))[:15]:     # ties broken by name: same pairs on every run
            if n >= max(3, 0.05 * min(len(ka), len(kB[fb]))): test(fa, fb)
    bestA = {}; bestB = {}
    for (fa, fb), i in pairs.items():
        if i > bestA.get(fa, (None, -1))[1]: bestA[fa] = (fb, i)
        if i > bestB.get(fb, (None, -1))[1]: bestB[fb] = (fa, i)
    rows = []
    for (fa, fb), i in sorted(pairs.items(), key=lambda x: -x[1]):
        if i < 0: continue
        cut = max(thr(A, fa), thr(B, fb)); rec = bestA[fa][0] == fb and bestB[fb][0] == fa
        if i < cut and not rec: continue
        rows.append(dict(family_A=fa, family_B=fb, kind='complex', identity=round(i, 1), cut=cut, homologous='yes' if i >= cut else 'no',
                         reciprocal_best='yes' if rec else 'no', unit_A=len(A.rep[fa]), unit_B=len(B.rep[fb]), bp_A=A.fam[fa]['confident_bp'], bp_B=B.fam[fb]['confident_bp'],
                         library_pair_check_verdict=chk.get(frozenset((fa, fb)), 'not checked'), method='representatives: k-mer prefilter (k=8), circular identity both strands'))
    mot = lambda G, f: canon_motif(f.split('_', 1)[1]) if '_' in f else canon_motif(G.rep.get(f, ''))
    mB = collections.defaultdict(list)
    for f in B.simple: mB[mot(B, f)].append(f)
    for fa in sorted(A.simple):
        for fb in mB.get(mot(A, fa), []):
            rows.append(dict(family_A=fa, family_B=fb, kind='simple repeat', identity=100.0, cut='same motif', homologous='yes', reciprocal_best='NA', unit_A=len(A.rep.get(fa, '')),
                             unit_B=len(B.rep.get(fb, '')), bp_A=A.fam[fa]['confident_bp'], bp_B=B.fam[fb]['confident_bp'],
                             library_pair_check_verdict=chk.get(frozenset((fa, fb)), 'not checked'), method='same canonical motif (rotation / reverse complement)'))
    say(f'homology {A.G}-{B.G}: {len(pairs)} representative pairs aligned, {sum(r["homologous"] == "yes" and r["kind"] == "complex" for r in rows)} complex pairs >= cut, '
        f'{sum(r["kind"] == "simple repeat" for r in rows)} simple-repeat pairs')
    return rows


def components(rows):
    par = {}
    def find(x):
        par.setdefault(x, x)
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for r in rows:
        if r['kind'] == 'complex' and r['homologous'] == 'yes': par[find(('A', r['family_A']))] = find(('B', r['family_B']))
    comp = collections.defaultdict(list)
    for x in list(par): comp[find(x)].append(x)
    return list(comp.values())


# ----------------------------------------------------------------------------------------------------------------- docs
HOWTO = """# Trees from satchain.out tree sets

The export writes sequences only; nothing is aligned and no tree is built. Every `monomers.fa` already has all copies on the
strand and in the rotation (unit start) of the family representative, so the copies can be aligned directly.
Tip labels: `species|family|subfamily|letter|array|chrom|start0|strand` (start0 = 0-based genomic start; strand = genomic strand on
which the copy reads like the family representative). Columns for colouring are in the `tips.tsv` next to each FASTA (same order).

## 1. Pick the copies of one family (from a level set)
    seqkit grep -r -p "\\|GarSat03\\|" Gar/tree_sets/subfamily/monomers.fa > GarSat03.fa
or use a cross-species set as it is: `cross_species/Gar_Mac/<set>/monomers.fa`.

## 2. Align
    mafft --auto --thread 4 --reorder GarSat03.fa > GarSat03.aln.fa
for a few thousand copies or units > 1 kb: `mafft --retree 2 --maxiterate 0 --thread 4 ...` (FFT-NS-2).
Optional trimming: `trimal -in GarSat03.aln.fa -out GarSat03.trim.fa -gt 0.5`.

## 3. Tree
    iqtree2 -s GarSat03.aln.fa -m MFP -B 1000 -T AUTO --prefix GarSat03
fast alternative: `FastTree -nt -gtr -gamma GarSat03.aln.fa > GarSat03.nwk`.
IQ-TREE keeps `|` in names; if a tool rewrites them, join back on the `tip_label` column after replacing `|` the same way.

## 4. Colour tips (e.g. colour = subfamily, shape = species, as in the alpha-satellite monomer trees of two macaques)
R / ggtree:
    library(ggtree); library(treeio); library(readr)
    tr <- read.tree("GarSat03.treefile"); tips <- read_tsv("tips.tsv")
    p <- ggtree(tr, layout = "circular") %<+% tips
    p + geom_tippoint(aes(colour = subfamily, shape = species), size = 1.2)
other columns to colour by: letter, variant, chrom, architecture_class, candidate_region, higher_order.
iTOL: upload the tree, then a DATASET_COLORSTRIP / TREE_COLORS file made from tips.tsv, e.g. (python)
    import csv; rows = list(csv.DictReader(open("tips.tsv"), delimiter="\\t"))
    pal = {}; cols = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"]
    with open("itol_subfamily.txt", "w") as fh:
        fh.write("TREE_COLORS\\nSEPARATOR TAB\\nDATA\\n")
        for r in rows: fh.write(f"{r['tip_label']}\\trange\\t{pal.setdefault(r['subfamily'], cols[len(pal) % len(cols)])}\\t{r['subfamily']}\\n")

## 5. Notes
- The sets are SAMPLES (up to N copies per group, spread over arrays, fixed seed): rerun the export with another `--seed` to test that
  a clade is not a sampling accident; `--per-group` changes N.
- Within one species, family > subfamily > letter nest exactly (de novo definitions); a letter-level tree shows the letters of
  families with >= 2 letters.
- Cross-species sets join families whose representatives pass the homology cut in `homologous_families.tsv`; read the identity
  and the `library_pair_check_verdict` column before calling a pair one family.
"""


def write_docs(out, man, a, version, gs, cmd, hrows, pair):
    readme = [f'# satchain.out ({version})', '',
              f'Written {datetime.datetime.now():%Y-%m-%d %H:%M} by `code/satchain_export.py` (SatChain {version}). Command:', '', f'    {cmd}', '',
              'The satellite counterpart of the standard EDTA outputs (library FASTA, annotation, summary): one tidy set of files per genome. '
              'Everything is READ from the finished SatChain tables and repackaged; the de novo definitions (family / subfamily / letter) are not changed.', '',
              '## Inputs used', f'- definitions: `{a.defs}`', f'- run folder: `{a.run}` (cat59 catalogue, runs_of_record)', f'- architecture: `{a.arch or "none"}` (loci.tsv)']
    for g in gs: readme.append(f'- step-03 copies {g.G}: ' + ', '.join(f'`{t}`' for t in g.copy_tables))
    readme += ['', '## Files per genome (`<G>/`)',
               '| file | what |', '|---|---|',
               '| library_family.fa | representative of each complex family (header: level, family, unit_bp, bp_in_genome = bp of runs of record, confident_bp of the definitions, arrays, subfamilies, letters, status) |',
               '| library_subfamily.fa | representative class consensus of each subfamily |',
               '| library_letter.fa | consensus of each letter (letters_book.fa) |',
               '| library_simple_repeats.fa | simple-repeat families (micro / low complexity) |',
               '| satellites.gff3 / satellites.bed | one feature per run of record: family, subfamily, letter, kind, unit, copies, identity, array, locus architecture class, candidate region, higher-order flag |',
               '| copies.bed.gz | (only with --copies-bed) every step-03 copy |',
               '| summary.tsv / summary.txt | per family and subfamily: bp, % genome, runs, arrays, copies, unit, chromosomes, letters; totals by kind; check against family_totals.tsv |',
               '| tree_sets/<level>/monomers.fa + tips.tsv | sampled monomer copies for trees, level = family / subfamily / letter |',
               '', f'## Cross-species (`cross_species/{pair[0]}_{pair[1]}/`)' if pair else '## Cross-species: not written (one genome)',
               '- homologous_families.tsv: family pairs of the two genomes (identity of the representatives, cut, reciprocal best, library_pair_check verdict).',
               '- <set>/monomers.fa + tips.tsv: both species\' sampled copies of one group of homologous complex families (subfamily-level samples).',
               '- requested_<set>/: with --families naming families of both genomes, one more set of exactly those families even when their representatives fall below the homology cut (the measured identity is in MANIFEST.tsv and homologous_families.tsv).', '',
               '## Conventions',
               '- Strand and rotation: every sequence of a family (library, tree set) is on the strand and in the rotation of the family representative (family_representatives.fa); in a cross-species set, on that of the first family of the set (genome A).',
               '- Coordinates: BED and tips.tsv 0-based half-open (start0, end); GFF3 1-based closed.',
               '- Strand in the annotation = strand of the run relative to the family representative (majority strand of its copies, read through the dominant class); "." = unknown or simple repeat.',
               '- Subfamily / letter of a run = those of its dominant monomer class when that class belongs to the run family in the de novo definitions; else NA. Run family = family of record (catalogue).',
               f'- Tree-set sampling: complete copies, identity >= {a.min_identity}, up to {a.per_group} per group, arrays shuffled (seed {a.seed}) then round-robin, random copies inside an array. '
               'Subfamily / letter sets only hold families with >= 2 subfamilies / letters unless --all-groups. Simple repeats left out unless --include-simple.',
               '- higher_order: v4.9 n-mer label (03_unit_reduction.tsv / catalogue hor columns), "subunit" for sub-unit classes (C01s1), "none"; "NA" = the step-03 tables of this version hold no n-mer information (v4.8).',
               '- variant (tips.tsv): the letter variant of copy_variants.tsv, known only for copies the definitions step itself sampled; NA otherwise.',
               '- kind: satellite (unit >= 100 bp), minisatellite (7-99 bp), simple repeat, gene array, unresolved.', '',
               'See trees_howto.md for alignment / tree commands and MANIFEST.tsv for every file with its row count and sources.']
    p = os.path.join(out, 'README.md'); open(p, 'w', newline='\n').write('\n'.join(readme) + '\n'); man.append((p, '', '', len(readme), 'what each file is, conventions, version, command', ''))
    p = os.path.join(out, 'trees_howto.md'); open(p, 'w', newline='\n').write(HOWTO); man.append((p, '', '', HOWTO.count('\n'), 'MAFFT / IQ-TREE / FastTree commands and tip colouring (ggtree, iTOL)', ''))
    p = os.path.join(out, 'MANIFEST.tsv')
    with open(p, 'w', newline='\n') as fh:
        fh.write('file\tgenome\tlevel\tn_sequences_or_rows\tbytes\tdescription\tsource_tables\n')
        for f, g, lv, n, d, s in man: fh.write(f'{os.path.relpath(f, out)}\t{g}\t{lv}\t{n}\t{os.path.getsize(f)}\t{d}\t{s}\n')
        fh.write(f'MANIFEST.tsv\t\t\t{len(man)}\t\tthis file\t\n')


# ----------------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=os.path.dirname(HERE), help='project root (default: parent of the code folder)')
    ap.add_argument('--defs', help='definitions folder holding <G>/families.tsv (default: newest denovo_final_v<NN> / denovo_final_<date>)')
    ap.add_argument('--run', help='run folder (default <root>/run)')
    ap.add_argument('--arch', help='architecture folder with loci.tsv (default: newest architecture_*; "none" to skip)')
    ap.add_argument('--copies-dirs', nargs='+', help='step-03 folders; {G} is replaced by the genome (default out/fClaHyb_{G}_satellites new03_{G})')
    ap.add_argument('--out', help='output folder (default <root>/satchain_out)')
    ap.add_argument('--genomes', nargs='+', help='genomes (default: all sub-folders of the definitions folder)')
    ap.add_argument('--families', nargs='+', help='restrict the tree sets to these families (any genome; libraries, annotation and summary stay complete)')
    ap.add_argument('--pair', nargs=2, metavar=('A', 'B'), help='cross-species sets for these two genomes (default: the first two genomes found)')
    ap.add_argument('--no-pair', action='store_true', help='no cross-species sets')
    ap.add_argument('--per-group', type=int, default=50, help='copies per family / subfamily / letter in the tree sets (default 50)')
    ap.add_argument('--min-identity', type=float, default=85.0, help='minimum step-03 identity of a sampled copy (default 85, as for the subfamilies)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--all-groups', action='store_true', help='subfamily / letter sets also for families with one subfamily / letter')
    ap.add_argument('--include-simple', action='store_true', help='also sample simple-repeat families')
    ap.add_argument('--no-trees', action='store_true', help='skip the tree sets (libraries, annotation, summary only)')
    ap.add_argument('--copies-bed', action='store_true', help='also write copies.bed.gz (every step-03 copy; large)')
    a = ap.parse_args()
    root = os.path.abspath(a.root); version = version_of(root)
    if not a.defs:
        a.defs, other = pick_defs(root)
        if not a.defs: sys.exit(f'no definitions folder (denovo_final_v<NN> or denovo_final_<YYYY-MM-DD> with <G>/families.tsv) in {root}; give --defs')
        if other: print('   (not picked: ' + ', '.join(sorted(other)) + ')')
    a.run = a.run or os.path.join(root, 'run')
    a.arch = None if a.arch == 'none' else (a.arch or pick_arch(root))
    a.out = os.path.abspath(a.out or os.path.join(root, 'satchain_out'))
    if os.path.commonpath([a.out, HERE]) == HERE: sys.exit(f'refusing to write into the code folder: {a.out}')
    gen = a.genomes or sorted(d for d in os.listdir(a.defs) if os.path.exists(os.path.join(a.defs, d, 'families.tsv')))
    pair = None if a.no_pair else (tuple(a.pair) if a.pair else (tuple(gen[:2]) if len(gen) >= 2 else None))
    if pair:
        for x in pair:
            if x not in gen: gen.append(x)
    cmd = 'python -E -P ' + ' '.join([os.path.join(HERE, 'satchain_export.py')] + sys.argv[1:])
    print(f'== satchain_export {version} | root {root}\n   definitions {a.defs}\n   run {a.run}\n   architecture {a.arch or "none"}\n   genomes {" ".join(gen)} | pair {pair} | '
          f'families {a.families or "all"} | per group {a.per_group} | identity >= {a.min_identity} | seed {a.seed}\n   output {a.out}', flush=True)
    os.makedirs(a.out, exist_ok=True); man = []; gs = {}
    for G in gen:
        g = Genome(G, a, root); g.v49 = any(os.path.exists(os.path.join(os.path.dirname(t), '03_unit_reduction.tsv')) for t in g.copy_tables) or any('hor_n' in r for r in list(g.cat.values())[:1])
        gs[G] = g
        say(G, f'{len(g.fam)} families, {len(g.sub)} subfamilies, {len(g.let)} letters, {len(g.cls)} classes with a family, {len(g.runs)} runs; copies: {", ".join(g.copy_tables) or "NONE"}')
        od = os.path.join(a.out, G); os.makedirs(od, exist_ok=True)
        write_libraries(g, od, man)
        ann = annotate_runs(g); write_annotation(g, ann, od, man, version)
        g.check = write_summary(g, ann, od, man, version, a)
        if a.copies_bed: write_copies_bed(g, od, man, None)
    hrows = []
    if pair:
        A, B = gs[pair[0]], gs[pair[1]]; hrows = homology(A, B, a.run)
        hd = os.path.join(a.out, 'cross_species', f'{pair[0]}_{pair[1]}'); os.makedirs(hd, exist_ok=True); p = os.path.join(hd, 'homologous_families.tsv')
        IO.write_table(p, hrows) if hrows else open(p, 'w').write('family_A\tfamily_B\n')
        man.append((p, f'{pair[0]}+{pair[1]}', 'family', len(hrows), 'family pairs between the two genomes (homologous = yes: identity >= cut); reciprocal-best pairs below the cut are listed with homologous = no', 'family_representatives.fa of both, families.tsv family_threshold, library_pair_check/pairs_check.tsv'))
    if not a.no_trees:
        sel = {G: None for G in gs}
        comps = components(hrows) if pair else []
        if a.families:
            want = set(a.families)
            for G, g in gs.items(): sel[G] = {f for f in g.fam if f in want}
            if pair:
                for c in comps:
                    if any(f in want for _, f in c):
                        for side, f in c: sel[pair[0] if side == 'A' else pair[1]].add(f)
        picked = {}
        for G, g in gs.items():
            fams = set(g.fam) if sel[G] is None else sel[G]
            if not a.include_simple: fams -= g.simple
            fams = {f for f in fams if f in g.rep}
            if not fams: say(G, 'no family selected for the tree sets'); continue
            p_, m_ = sample(g, a, fams); picked[G] = (p_, m_); write_tree_sets(g, p_, m_, os.path.join(a.out, G), man, a)
        if pair and pair[0] in picked and pair[1] in picked:
            A, B = gs[pair[0]], gs[pair[1]]; hd = os.path.join(a.out, 'cross_species', f'{pair[0]}_{pair[1]}'); nset = 0
            byfam = {G: collections.defaultdict(list) for G in pair}
            for G in pair:
                pk, mm = picked[G]
                for k in sorted(set(mm['subfamily'])): byfam[G][pk[k]['family']].append(pk[k])
            todo = [(sorted(f for s, f in c if s == 'A'), sorted(f for s, f in c if s == 'B'), 'homologous') for c in sorted(comps, key=lambda c: sorted(f for _, f in c))]
            if a.families:                                             # the families asked for: one set of exactly those, whatever the cut says
                ra = sorted(f for f in a.families if f in A.fam); rb = sorted(f for f in a.families if f in B.fam)
                if ra and rb and all((sorted(x[0]), sorted(x[1])) != (ra, rb) for x in todo):
                    hv = {(r['family_A'], r['family_B']): r for r in hrows}
                    note = '; '.join(f"{x}-{y}: " + (f"identity {hv[(x, y)]['identity']} %, cut {hv[(x, y)]['cut']}, homologous {hv[(x, y)]['homologous']}, reciprocal best {hv[(x, y)]['reciprocal_best']}" if (x, y) in hv else 'no representative match') for x in ra for y in rb)
                    todo.append((ra, rb, 'requested by --families (' + note + ')'))
            for fa, fb, why in todo:
                if why == 'homologous':
                    desc = f'homologous families {", ".join(fa + fb)}: both species, strand/rotation of {fa[0]}'
                else:
                    desc = f'families {", ".join(fa + fb)} {why}: both species, strand/rotation of {fa[0]}'; say('requested cross-species set:', desc)
                if not (any(byfam[pair[0]].get(f) for f in fa) and any(byfam[pair[1]].get(f) for f in fb)): continue
                ref = A.rep[fa[0]]; items = []
                for G, fl in ((pair[0], fa), (pair[1], fb)):
                    for f in fl:
                        for d in sorted(byfam[G].get(f, []), key=lambda d: (d['subfamily'], d['letter'], d['chrom'], d['start0'])):
                            sign, sq, _ = orient(ref, d['seq_out']); d2 = dict(d)
                            if sign == -1:
                                d2['strand_out'] = {'+': '-', '-': '+'}.get(d['strand_out'], '.'); d2['label'] = d['label'].rsplit('|', 1)[0] + '|' + d2['strand_out']
                            d2['seq_out'] = sq; items.append((gs[G], d2, sq))
                name = '+'.join(fa + fb); name = name if len(name) <= 120 else f'{fa[0]}+{fb[0]}+{len(fa) + len(fb) - 2}more'
                if why != 'homologous': name = 'requested_' + name
                write_set(os.path.join(hd, name), items, man, f'{pair[0]}+{pair[1]}', 'family (subfamily samples)', desc,
                          'tree_sets/subfamily samples of both genomes, homologous_families.tsv'); nset += 1
            say(f'cross-species sets written: {nset}')
    write_docs(a.out, man, a, version, list(gs.values()), cmd, hrows, pair)
    tot = sum(os.path.getsize(f) for f, *_ in man)
    say(f'done: {len(man)} files, {tot / 1e6:.1f} MB in {a.out}')


if __name__ == '__main__':
    main()
