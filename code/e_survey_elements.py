"""e_survey_elements.py  (2026-11-20, E-element survey)
Build the element set for the genome-wide E-element survey and its NEG- shuffled controls.
Sources: (1) Mac_SAT01513 elements >= 12 bp (extras/ACn_split_check), with E3/E5/E6 merged into one 15-bp element
CTGTGTAAGCTGTGC; (2) element libraries extras/compounds_v2/{Gar,Mac}_elements.tsv (status == 'element',
reference >= 15 bp, top by copies, up to 40 per genome); a genome whose v2 run log has no 'done' line is skipped
(re-run this script after it finishes; row order SAT01513 -> Gar -> Mac keeps earlier shuffle seeds unchanged).
Low-complexity sequences (>= 60% of the element inside one pure tandem tract of period 1-4) are skipped: they are
simple sequence themselves and would match every (motif)n tract.
Edit allowance k = floor(L/12): 12-23 bp -> 1, 24-35 -> 2, 36-47 -> 3 (substitutions + indels).
NEG- controls: 3 mononucleotide shuffles per element (composition kept), same k; seeds fixed.
Output: extras/e_survey_2026-11-20/elements_scanned.tsv"""
import sys, os, random
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
B = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; OUT = B + 'extras/e_survey_2026-11-20/'
NPER = 40; NREP = 3
def simple_frac(s):
    best = 0
    for p in (1, 2, 3, 4):
        run = 0
        for i in range(p, len(s)):
            run = run + 1 if s[i] == s[i - p] else 0
            best = max(best, run + p if run else 0)
    return best / len(s)
def shuffles(s, n, seed):
    r = random.Random(seed); out = []
    while len(out) < n:
        x = list(s); r.shuffle(x); x = ''.join(x)
        if x != s and x != sq.rc(s) and x not in out: out.append(x)
    return out
rows = []
merged = {'E3', 'E5', 'E6'}
for r in io.rows(B + 'extras/ACn_split_check/Mac_SAT01513_elements.tsv'):
    s = r['consensus_GT_orientation']
    if r['element'] in merged:
        if r['element'] != 'E5': continue
        rows.append(dict(element='SAT01513_E3/5/6', source='Mac_SAT01513', genome_of_library='Mac', motif='AC', sequence=s, library_copies=40, note='E3+E5+E6 merged (one element, (AC)n boundary differs)'))
    elif len(s) >= 12:
        rows.append(dict(element='SAT01513_' + r['element'], source='Mac_SAT01513', genome_of_library='Mac', motif='AC', sequence=s, library_copies=r['copies'], note=''))
lib = 'compounds_v2'
def lib_done(G):
    p = B + f'extras/{lib}/run_{G}.log'
    return os.path.exists(p) and any(l.startswith(f'{G} done') for l in open(p))
for G in ('Gar', 'Mac'):
    if not lib_done(G): print(G, 'library not finished yet - skipped'); continue
    el = [r for r in io.rows(B + f'extras/{lib}/{G}_elements.tsv') if r['status'] == 'element' and int(r['reference_bp']) >= 15]
    el.sort(key=lambda r: (-int(r['copies']), -int(r['reference_bp'])))
    n = 0
    for r in el:
        s = r['reference_sequence']
        if simple_frac(s) >= 0.6: continue
        if any(x['sequence'] in (s, sq.rc(s)) for x in rows): continue
        rows.append(dict(element=r['element'], source=lib, genome_of_library=G, motif=r['motif'], sequence=s, library_copies=r['copies'], note=''))
        n += 1
        if n >= NPER: break
out = []
for i, r in enumerate(rows):
    L = len(r['sequence']); k = L // 12
    out.append(dict(r, kind='real', parent=r['element'], length=L, k=k, simple_frac=round(simple_frac(r['sequence']), 2)))
    for j, x in enumerate(shuffles(r['sequence'], NREP, 1000 + i)):
        out.append(dict(r, element=f"NEG-shuf{j+1}_{r['element']}", sequence=x, kind='NEG-shuffle', parent=r['element'], length=L, k=k, simple_frac=round(simple_frac(x), 2)))
io.write_table(OUT + 'elements_scanned.tsv', out)
print(lib, len(rows), 'elements', len(out), 'patterns')
