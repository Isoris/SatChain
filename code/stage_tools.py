#!/usr/bin/env python3
"""stage_tools.py (SatChain v5.0, 2026-11-25; NEW): the small glue steps that the old shell drivers did inline (cp, awk, sed, mv), as
named commands so that the DAG can declare their inputs and outputs. No analysis happens here.

  pin      --dest F [--src F] [--md5 X] [--empty-ok]    an INPUT OF RECORD enters the run: copy src to dest, md5 written next to it
           (dest.pin.txt: source, md5, date). Without --src: dest must already exist (another stage made it), or, with --empty-ok,
           an empty file is written and said so (a genome that has no such input, e.g. no earlier family library).
  copyset  --src DIR --dest DIR --files F [F ...] [--optional F ...]   copy step-03 tables to the working folder; MANIFEST_md5.tsv
  snapshot --dir DIR --files F [...]                    write MANIFEST_md5.tsv for files in place
  rmtree   PATH                                         remove a folder INSIDE the run root (refuses anything else)
  bed02    --arrays 02.tsv --out bed                    chrom, start, end, array_id of a 02 table (was an awk line of run_chain_fresh.sh)
  runs53   --cat 59_catalogue.tsv --out runs.tsv        catalogue rows with source == existing and element_class == satellite (was awk)
  satlib   --out satlib.fa --lib G=fasta [G=fasta ...]  one library, names '>G|name' (was a sed loop); missing or empty files are skipped and listed
  support  --genome G --dest DIR                        definitions step 0: support.tsv rebuilt (an old one is moved aside, never reused)
  prepfasta --src FA --out FA                          a genome enters: sequence names made safe ('|' and blanks -> '_'), 60-bp lines, .fai written
  concat   --src DIR [DIR ...] --dest DIR --files F [F ...]   one table per name from several folders (header once); MANIFEST_md5.tsv
  gaps     --fasta FA --out BED [--min-n 1]             assembly gaps = runs of N in the FASTA (for a genome without a gap file)
  sizes    --fasta FA --out TSV                         chromosome sizes (and FA.fai when absent)"""
import argparse, csv, datetime, hashlib, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 30)


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 24), b''): h.update(b)
    return h.hexdigest()


def manifest(d, files):
    with open(os.path.join(d, 'MANIFEST_md5.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('file\tbytes\tmd5\twritten\n')
        for f in files:
            p = os.path.join(d, f)
            if os.path.exists(p): fh.write(f'{f}\t{os.path.getsize(p)}\t{md5(p)}\t{datetime.datetime.now():%F %T}\n')


def rekey_seeds(seeds, arrays, out):
    """step-03 seed units are keyed by array_id, and the ids of a de novo run are not those of the run the seeds were made in. Each seed
    row has the genomic stretch it was found in (chrom, stretch_start, stretch_end): the row is given the id of the array of THIS run
    (02 tables in `arrays`) that contains the whole stretch; a seed whose stretch lies in no array, or only partly in one, is dropped
    and listed with the reason (never attached to another array by id). Returns (rows, kept, dropped)."""
    import bisect, collections, csv
    A = collections.defaultdict(list)
    for p in arrays:
        if not os.path.exists(p): continue
        for r in csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'): A[r['chrom']].append((int(r['start_0based']), int(r['end']), r['array_id']))
    for c in A: A[c].sort()
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True); n = k = 0; drop = []
    with open(seeds, newline='', encoding='utf-8') as fi, open(out, 'w', newline='', encoding='utf-8') as fo:
        rd_ = csv.DictReader(fi, delimiter='\t'); w = csv.DictWriter(fo, rd_.fieldnames + ['array_id_source'], delimiter='\t', lineterminator='\n'); w.writeheader()
        for r in rd_:
            n += 1; s, e = int(r['stretch_start']), int(r['stretch_end']); v = A.get(r['chrom'], []); i = bisect.bisect_right(v, (s, float('inf'), '')) - 1
            cand = [x for x in v[max(0, i - 3): i + 4] if x[0] <= s and e <= x[1]]            # arrays of one table do not overlap; the sat and new tables may
            if len(cand) >= 1:
                best = min(cand, key=lambda x: (x[1] - x[0], x[2])); r['array_id_source'] = r['array_id']; r['array_id'] = best[2]; w.writerow(r); k += 1
            else:
                part = any(x[0] < e and s < x[1] for x in v[max(0, i - 3): i + 4])
                drop.append((r['array_id'], r['chrom'], s, e, 'stretch only partly inside an array of this run' if part else 'no array of this run at the stretch'))
    with open(out + '.dropped.tsv', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('array_id_source\tchrom\tstretch_start\tstretch_end\treason\n'); fh.writelines('\t'.join(map(str, x)) + '\n' for x in drop)
    return n, k, len(drop)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('pin'); p.add_argument('--dest', required=True); p.add_argument('--src', default=''); p.add_argument('--md5', default=''); p.add_argument('--empty-ok', action='store_true'); p.add_argument('--fallback', default='', help='copied to dest only when dest does not exist yet')
    p = sub.add_parser('copyset'); p.add_argument('--src', required=True); p.add_argument('--dest', required=True); p.add_argument('--files', nargs='+', required=True); p.add_argument('--optional', nargs='*', default=[])
    p = sub.add_parser('snapshot'); p.add_argument('--dir', required=True); p.add_argument('--files', nargs='+', required=True)
    p = sub.add_parser('rmtree'); p.add_argument('path')
    p = sub.add_parser('bed02'); p.add_argument('--arrays', required=True); p.add_argument('--out', required=True)
    p = sub.add_parser('runs53'); p.add_argument('--cat', required=True); p.add_argument('--out', required=True)
    p = sub.add_parser('satlib'); p.add_argument('--out', required=True); p.add_argument('--lib', nargs='+', required=True)
    p = sub.add_parser('support'); p.add_argument('--genome', required=True); p.add_argument('--dest', required=True)
    p = sub.add_parser('gaps'); p.add_argument('--fasta', required=True); p.add_argument('--out', required=True); p.add_argument('--min-n', type=int, default=1)
    p = sub.add_parser('rekeyseeds'); p.add_argument('--seeds', required=True); p.add_argument('--arrays', nargs='+', required=True); p.add_argument('--out', required=True)
    p = sub.add_parser('prepfasta'); p.add_argument('--src', required=True); p.add_argument('--out', required=True)
    p = sub.add_parser('concat'); p.add_argument('--src', nargs='+', required=True); p.add_argument('--dest', required=True); p.add_argument('--files', nargs='+', required=True)
    p = sub.add_parser('sizes'); p.add_argument('--fasta', required=True); p.add_argument('--out', required=True)
    a = ap.parse_args()
    if a.cmd == 'rekeyseeds':
        n, k, d = rekey_seeds(a.seeds, a.arrays, a.out); print(f'seeds {n}: kept under the array id of this run {k}, dropped {d} (no array of this run contains the stretch; listed in {a.out}.dropped.tsv)')
    elif a.cmd == 'pin':
        os.makedirs(os.path.dirname(a.dest) or '.', exist_ok=True)
        if a.src and os.path.exists(a.src):
            m = md5(a.src)
            if a.md5 and m != a.md5: sys.exit(f'!! pin: md5 of {a.src} is {m}, the config says {a.md5}: the input of record changed (stop)')
            if not (os.path.exists(a.dest) and md5(a.dest) == m): shutil.copy2(a.src, a.dest)
            open(a.dest + '.pin.txt', 'w', encoding='utf-8').write(f'input of record\nsource\t{a.src}\nmd5\t{m}\npinned\t{datetime.datetime.now():%F %T}\n')
            print(f'pinned {a.dest} <- {a.src} (md5 {m})')
        elif a.src: sys.exit(f'!! pin: source {a.src} not found')
        elif os.path.exists(a.dest): print(f'{a.dest} present (made by a stage of this run)')
        elif a.fallback and os.path.exists(a.fallback):
            shutil.copy2(a.fallback, a.dest)
            open(a.dest + '.pin.txt', 'w', encoding='utf-8').write(f'fallback copy (no stage of this run wrote the file)\nsource\t{a.fallback}\nmd5\t{md5(a.fallback)}\n')
            print(f'{a.dest} <- {a.fallback} (fallback: no stage of this run wrote it)')
        elif a.empty_ok:
            open(a.dest, 'w').close(); open(a.dest + '.pin.txt', 'w', encoding='utf-8').write(f'EMPTY: this genome has no such input of record\nwritten\t{datetime.datetime.now():%F %T}\n')
            print(f'NOTE {a.dest}: no input of record configured for this genome; an EMPTY file was written')
        else: sys.exit(f'!! pin: {a.dest} is absent and no source is configured: set the pinned input in config/genomes.toml or enable the stage that makes it')
    elif a.cmd == 'copyset':
        os.makedirs(a.dest, exist_ok=True); done = []
        for f in a.files + a.optional:
            s = os.path.join(a.src, f)
            if not os.path.exists(s):
                if f in a.optional: continue
                sys.exit(f'!! copyset: {s} missing')
            shutil.copy2(s, os.path.join(a.dest, f)); done.append(f)
        manifest(a.dest, done); print(f'copied {len(done)} files {a.src} -> {a.dest}')
    elif a.cmd == 'snapshot': manifest(a.dir, a.files); print(f'manifest written in {a.dir}')
    elif a.cmd == 'rmtree':
        import sc5
        root = os.path.normcase(os.path.abspath(sc5.run_root())); p = os.path.normcase(os.path.abspath(a.path))
        if not p.startswith(root + os.sep) or p == root: sys.exit(f'!! rmtree: {a.path} is not inside the run root {root}: refused')
        if os.path.isdir(p): shutil.rmtree(p); print('removed', a.path)
        else: print('nothing to remove', a.path)
    elif a.cmd == 'bed02':
        n = 0
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fo:
            for r in csv.DictReader(open(a.arrays, encoding='utf-8'), delimiter='\t'): fo.write(f'{r["chrom"]}\t{r["start_0based"]}\t{r["end"]}\t{r["array_id"]}\n'); n += 1
        print(n, 'arrays ->', a.out)
    elif a.cmd == 'runs53':
        n = 0; os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
        with open(a.cat, encoding='utf-8') as fi, open(a.out, 'w', encoding='utf-8', newline='\n') as fo:
            h = fi.readline(); fo.write(h); c = h.rstrip('\n').split('\t'); i, j = c.index('source'), c.index('element_class')
            for l in fi:
                f = l.rstrip('\n').split('\t')
                if f[i] == 'existing' and f[j] == 'satellite': fo.write(l); n += 1
        print(n, 'runs ->', a.out)
    elif a.cmd == 'satlib':
        os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True); n = 0; skipped = []
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fo:
            for spec in a.lib:
                G, p = spec.split('=', 1)
                if os.path.exists(p + '.v45'): p = p + '.v45'      # the library of record is kept as *.v45 once the definitions replaced the file
                if not os.path.exists(p) or os.path.getsize(p) == 0: skipped.append(G); continue
                for l in open(p, encoding='utf-8'):
                    if l.startswith('>'): fo.write(f'>{G}|{l[1:]}'); n += 1
                    else: fo.write(l)
        print(f'{a.out}: {n} consensuses' + (f'; no library for {", ".join(skipped)}' if skipped else ''))
    elif a.cmd == 'support':
        d = os.path.join(a.dest); os.makedirs(d, exist_ok=True); p = os.path.join(d, 'support.tsv')
        if os.path.exists(p): os.replace(p, p + f'.prev_{datetime.datetime.now():%Y%m%d_%H%M%S}'); print('old support.tsv moved aside')   # RISKS A7: never reuse
        import denovo_graph as g
        r = g.support_table(a.genome, d); print(a.genome, len(r), 'classes in', p)
    elif a.cmd == 'prepfasta':
        os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True); idx = []; W = 60
        st = dict(name=None, n=0, off=0, start=0, buf='')
        with open(a.src, encoding='utf-8') as fi, open(a.out, 'w', encoding='utf-8', newline='\n') as fo:
            def flush(final=False):
                while len(st['buf']) >= W or (final and st['buf']):
                    piece = st['buf'][:W]; fo.write(piece + '\n'); st['off'] += len(piece) + 1; st['n'] += len(piece); st['buf'] = st['buf'][W:]
            for line in fi:
                if line.startswith('>'):
                    if st['name'] is not None: flush(True); idx.append((st['name'], st['n'], st['start']))
                    st['name'] = line[1:].split()[0].replace('|', '_'); h = '>' + st['name'] + '\n'; fo.write(h); st['off'] += len(h); st['start'] = st['off']; st['n'] = 0; st['buf'] = ''
                else: st['buf'] += line.strip(); flush()
            if st['name'] is not None: flush(True); idx.append((st['name'], st['n'], st['start']))
        with open(a.out + '.fai', 'w', encoding='utf-8', newline='\n') as fh:
            for k, L, s0 in idx: fh.write(f'{k}\t{L}\t{s0}\t{W}\t{W + 1}\n')
        open(a.out + '.source.txt', 'w', encoding='utf-8').write(f'source\t{a.src}\nmd5\t{md5(a.src)}\nnames\t| and blanks replaced by _\n')
        print(f'{len(idx)} sequences, {sum(x[1] for x in idx):,} bp -> {a.out} (+ .fai)')
    elif a.cmd == 'concat':
        os.makedirs(a.dest, exist_ok=True)
        for f in a.files:
            n = 0; head = None
            with open(os.path.join(a.dest, f), 'w', encoding='utf-8', newline='\n') as fo:
                for d in a.src:
                    sp = os.path.join(d, f)
                    if not os.path.exists(sp): sys.exit(f'!! concat: {sp} missing')
                    with open(sp, encoding='utf-8') as fi:
                        h = fi.readline()
                        if head is None: head = h; fo.write(h if h.endswith('\n') else h + '\n')
                        elif h != head: sys.exit(f'!! concat: {sp} has another header than the first table')
                        for line in fi: fo.write(line); n += 1
            print(f'{f}: {n} rows from {len(a.src)} folders -> {a.dest}')
        manifest(a.dest, a.files)
    elif a.cmd in ('gaps', 'sizes'):
        os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True); name = None; pos = 0; run0 = None; sizes = []; n = 0
        fo = open(a.out, 'w', encoding='utf-8', newline='\n')
        def close():
            nonlocal run0, n
            if a.cmd == 'gaps' and run0 is not None and pos - run0 >= a.min_n: fo.write(f'{name}\t{run0}\t{pos}\n'); n += 1
            run0 = None
        for line in open(a.fasta, encoding='utf-8'):
            if line.startswith('>'):
                if name is not None: close(); sizes.append((name, pos))
                name = line[1:].split()[0]; pos = 0; continue
            s = line.strip()
            if a.cmd == 'gaps':
                if 'N' not in s and 'n' not in s:
                    close(); pos += len(s); continue
                for ch in s:
                    if ch in 'Nn':
                        if run0 is None: run0 = pos
                    elif run0 is not None: close()
                    pos += 1
            else: pos += len(s)
        if name is not None: close(); sizes.append((name, pos))
        if a.cmd == 'sizes':
            for k, v in sizes: fo.write(f'{k}\t{v}\n')
            print(len(sizes), 'sequences ->', a.out)
        else: print(n, 'gaps ->', a.out)
        fo.close()


if __name__ == '__main__':
    main()
