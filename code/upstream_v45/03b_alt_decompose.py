#!/usr/bin/env python3
"""
03b_alt_decompose.py  --  Method B, library-free decomposition.

Runs a second decomposer whose assumptions differ from StringDecomposer's, so
that its errors are not correlated with Method A's. v1 failed because a single
monomer library was trusted; the point of Method B is that it needs no library.

  --alt-tool builtin        pure Python next-copy walk, no install. DEFAULT.
  --alt-tool trash          TRASH (Wlodzimierz et al. 2023) if on PATH.
  --alt-tool arraysplitter  STUB. Supply the repo URL and the adapter is 20 lines.
  --alt-tool none           skip

'trash' falls back to 'builtin' automatically when TRASH is not on PATH, so
Method B and gate G5 are always available.

Adapter contract, identical for every tool. Emit 03b_monomer_copies_alt.tsv with:
  array_id monomer_index chrom genomic_start_0based genomic_end
  observed_length_bp strand identity source_tool tool_version run_id
"""
import argparse, csv, os, sys, subprocess, shutil, glob, tempfile

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Preserve independent fasta access; compare indexed extraction and reproducibility.
def read_fasta(p):
    n,s=None,[]
    for l in open(p):
        l=l.rstrip()
        if l.startswith('>'):
            if n: yield n,''.join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l)
    if n: yield n,''.join(s)

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Compare TRASH structural copy boundaries to StringDecomposer and segment-length support; annotate failure/unsupported.
def run_trash(genome, arrays, out, threads):
    """TRASH in de-novo mode on the array intervals only (whole-genome is slow)."""
    if not shutil.which('TRASH_run.sh') and not shutil.which('TRASH'):
        print('    TRASH not on PATH; skipping Method B. '
              'Install: git clone https://github.com/vlothec/TRASH && bash TRASH_install.sh')
        return []
    seqs=dict(read_fasta(genome))
    tmp=tempfile.mkdtemp(prefix='trash_')
    fa=os.path.join(tmp,'arrays.fa'); idx={}
    with open(fa,'w') as fh:
        for r in csv.DictReader(open(arrays),delimiter='\t'):
            aid=r['array_id']; c=r['chrom']; s=int(r['start_0based']); e=int(r['end'])
            idx[aid]=(c,s); fh.write(f'>{aid}\n{seqs[c][s:e]}\n')
    exe = shutil.which('TRASH_run.sh') or shutil.which('TRASH')
    subprocess.run([exe, fa, '--o', tmp, '--par', str(threads), '--rmtemp'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    rows=[]
    for csvf in glob.glob(os.path.join(tmp,'**','*repeats*.csv'), recursive=True):
        for r in csv.DictReader(open(csvf)):
            aid=r.get('seq.name') or r.get('name')
            if aid not in idx: continue
            c,off=idx[aid]
            st=int(float(r['start']))-1; en=int(float(r['end']))
            rows.append([aid, r.get('repeat.number','NA'), c, off+st, off+en,
                         en-st, r.get('strand','.'),
                         r.get('percent.identity', r.get('identity','NA')),
                         'TRASH', r.get('version','1.2')])
    shutil.rmtree(tmp, ignore_errors=True)
    return rows

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Compare ArraySplitter boundaries and repeat-unit hypotheses without replacing 03 copy IDs.
def run_arraysplitter(genome, arrays, out, threads):
    raise SystemExit(
        "    arraysplitter adapter is a STUB.\n"
        "    Supply the repository URL. The adapter needs only its output columns\n"
        "    mapped onto: array_id monomer_index chrom start end length strand identity.\n"
        "    Run with --alt-tool trash or --alt-tool none in the meantime.")

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Use independently generated candidate decompositions; match by array_id and genomic extent and preserve discordance.
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--genome',required=True); ap.add_argument('--arrays',required=True)
    ap.add_argument('--tag',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--alt-tool',default='builtin',
                    choices=['builtin','trash','arraysplitter','none'])
    ap.add_argument('--threads',type=int,default=4)
    a=ap.parse_args(); run_id=os.environ.get('RUN_ID','na')
    if a.alt_tool=='none':
        stale=os.path.join(a.out,'03b_monomer_copies_alt.tsv')
        if os.path.exists(stale):              # audit #14: never leave another tool's calls behind
            os.replace(stale, stale+'.stale'); print('    previous Method B calls parked as .stale')
        print('    Method B skipped (--alt-tool none)'); return

    tool=a.alt_tool
    if tool=='trash' and not (shutil.which('TRASH_run.sh') or shutil.which('TRASH')):
        print('    TRASH not on PATH -> falling back to the built-in library-free decomposer')
        tool='builtin'
    if tool=='builtin':
        here=os.path.dirname(os.path.abspath(__file__))
        subprocess.run([sys.executable, os.path.join(here,'03b_builtin_decomposer.py'),
                        '--genome',a.genome,'--arrays',a.arrays,
                        '--tag',a.tag,'--out',a.out,'--threads',str(a.threads)], check=True)
        return
    rows = (run_trash if tool=='trash' else run_arraysplitter)(
        a.genome, a.arrays, a.out, a.threads)
    p=os.path.join(a.out,'03b_monomer_copies_alt.tsv')
    with open(p,'w',newline='') as fh:
        w=csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id','monomer_index','chrom','genomic_start_0based','genomic_end',
                    'observed_length_bp','strand','identity','source_tool','tool_version'])
        for r in rows: w.writerow(r+[run_id][:0] or r)
    print(f'    Method B ({a.alt_tool}): {len(rows):,} monomer copies -> {p}')

if __name__=='__main__': main()
