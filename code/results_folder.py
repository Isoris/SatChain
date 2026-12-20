#!/usr/bin/env python3
"""results_folder.py (NEW 2026-12-18; author: one EDTA-style results folder with a short guide). Puts the final files of a finished run in
one folder, with a README that says which file answers which question and a manifest with checksums. It makes no new result: every file
is the file of the run, unchanged (same bytes); the numbers in the README are read from satDNA.sum.tsv by code.

  1_summary  2_annotation  3_each_base_once  4_libraries  5_tables  6_details  7_run   README.md   MANIFEST.tsv
--mode auto (default)  hard links when the drive can make them, else copies; which one is printed and is in the manifest
--mode link            hard links: no extra disk space; a link is the SAME file as in the run, so editing one changes both. Refused when the
                       drive cannot make them (another drive, exFAT)
--mode copy            independent copies, for sharing. Copies are refused when less than three times their size is free
--archive-old          an --out folder that holds files is first renamed to <out>_superseded_<time>; nothing is deleted
--mask soft|hard       also write <G>.satDNA.masked.fa: the genome with the bases of the report classes (3_each_base_once) in lower case
                       or as N. One genome size per genome; off by default
Stops before writing anything when the report is not finished, when a report file differs in size from its DONE.json, or when --out holds files.
usage: results_folder.py --run RUN [--out DIR] [--genomes Gar Mac] [--mode auto|link|copy] [--mask none|soft|hard]"""
import argparse, csv, datetime, hashlib, json, os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import timing_report
R = 'satdna_report'
# folder, name in the results folder, path in the run, what it is. {g} = genome
FILES = [
    ('1_summary', '{g}.satDNA.sum', R + '/{g}.satDNA.sum', 'START HERE. Text summary laid out like an EDTA .sum: bp and % of the genome per class, then the largest families'),
    ('1_summary', '{g}.satDNA.sum.tsv', R + '/{g}.satDNA.sum.tsv', 'the same numbers as a table'),
    ('1_summary', 'satDNA.sum.compare.tsv', R + '/satDNA.sum.compare.tsv', 'the genomes side by side'),
    ('2_annotation', '{g}.satDNA.features.gff3', R + '/{g}.satDNA.features.gff3', 'MAIN ANNOTATION: every array and tract whole; features of different classes may overlap'),
    ('2_annotation', '{g}.satDNA.features.bed', R + '/{g}.satDNA.features.bed', 'the same features as BED'),
    ('3_each_base_once', '{g}.satDNA.exclusive_view.out', R + '/{g}.satDNA.exclusive_view.out', 'RepeatMasker .out layout; every base in one class only. The score is not an alignment score'),
    ('3_each_base_once', '{g}.satDNA.exclusive_view.gff3', R + '/{g}.satDNA.exclusive_view.gff3', 'the same pieces as GFF3'),
    ('3_each_base_once', '{g}.satDNA.exclusive_view.bed', R + '/{g}.satDNA.exclusive_view.bed', 'the same pieces as BED'),
    ('4_libraries', 'satDNA_library.fa', 'satlib_labels/satDNA_library.fa', 'one representative sequence per family (like the EDTA TElib.fa); genome and class in the header'),
    ('4_libraries', 'satDNA_library.tsv', 'satlib_labels/satDNA_library.tsv', 'the same families with all their measures'),
    ('4_libraries', 'E_library.fa', 'epath/library/E_library.fa', 'library of the short elements (E elements) and modules inside simple-repeat tracts'),
    ('4_libraries', 'E_library.tsv', 'epath/library/E_library.tsv', 'the same entries with their measures'),
    ('5_tables', '{g}.satDNA.families.tsv', R + '/{g}.satDNA.families.tsv', 'bp, copies and arrays per family'),
    ('5_tables', '{g}.satDNA.by_chrom.tsv', R + '/{g}.satDNA.by_chrom.tsv', 'bp per chromosome'),
    ('5_tables', '{g}.satDNA.size_bins.tsv', R + '/{g}.satDNA.size_bins.tsv', 'bp per unit-length class (micro, mini, satellite)'),
    ('5_tables', '{g}.satDNA.overlaps.tsv', R + '/{g}.satDNA.overlaps.tsv', 'bp shared by two classes'),
    ('5_tables', '{g}.satDNA.counts.tsv', R + '/{g}.satDNA.counts.tsv', 'counts with their counting unit'),
    ('5_tables', '{g}.satDNA.not_reported.tsv', R + '/{g}.satDNA.not_reported.tsv', 'arrays without a line of their own in 3_each_base_once, each with the reason'),
    ('6_details', '{g}.satDNA.layers.gff3', R + '/{g}.satDNA.layers.gff3', 'all layers, large: also the class segments and the E elements, which are outside the main sum'),
    ('6_details', '{g}.satDNA.catalogue_labels.tsv', R + '/{g}.satDNA.catalogue_labels.tsv', 'all labels of every array'),
    ('6_details', '{g}.satDNA.kind_routes.tsv', R + '/{g}.satDNA.kind_routes.tsv', 'which rule gave the arrays their class'),
    ('6_details', '{g}.array_catalogue.tsv', 'run/cat59/59_catalogue_{g}.tsv', 'one row per array: position, unit, copies, identity, family'),
    ('6_details', '{g}.E_elements.tsv', 'epath/compounds/{g}_elements.tsv', 'the short elements found in simple-repeat tracts'),
    ('6_details', '{g}.E_element_copies.tsv', 'epath/compounds/{g}_element_copies.tsv', 'every copy of them, with its position'),
    ('6_details', 'locus_table.tsv', 'merge/locus_table.tsv', 'one row per locus: all layers together'),
    # ADDED 2026-12-20 (optional stages arch_major_arrays, arch_genes_near_arrays, arch_array_correspondence): ABSENT when they were not run
    ('8_array_context', 'major_arrays.tsv', 'architecture_v50/array_context/major_arrays.tsv', 'the major satellite array of every chromosome (main cluster of 200-240 bp runs)'),
    ('8_array_context', 'major_arrays_trace.tsv', 'architecture_v50/array_context/major_arrays_trace.tsv', 'every chromosome: its main cluster and why it has a major array or none (RNA-gene array cluster, no cluster)'),
    ('8_array_context', 'genes_within_200kb_all_loci.tsv', 'architecture_v50/array_context/genes_within_200kb_all_loci.tsv', 'every gene inside or within 200 kb of every array'),
    ('8_array_context', 'summary_all_loci.tsv', 'architecture_v50/array_context/summary_all_loci.tsv', 'per array: genes inside, within 50 / 100 / 200 kb, nearest gene on each side'),
    ('8_array_context', 'genes_within_200kb_major_arrays.tsv', 'architecture_v50/array_context/genes_within_200kb_major_arrays.tsv', 'the same rows for the major arrays'),
    ('8_array_context', 'summary_major_arrays.tsv', 'architecture_v50/array_context/summary_major_arrays.tsv', 'the same summary for the major arrays'),
    ('8_array_context', 'array_correspondence.tsv', 'architecture_v50/array_context/array_correspondence.tsv', 'every major array: its position on the corresponding chromosome of the other genome (H / O / N / U / X)'),
    ('8_array_context', 'array_correspondence_pairs.tsv', 'architecture_v50/array_context/array_correspondence_pairs.tsv', 'pairs of major arrays; reciprocal pair = H of each other'),
    ('7_run', 'REPORT_SOURCES.tsv', R + '/sources.tsv', 'the inputs of the report; an absent input is named'),
    ('7_run', 'REPORT_SETTINGS.json', R + '/satdna_report_params.json', 'the settings of the report'),
    ('7_run', 'LAYER_STATUS.tsv', 'release/RELEASE_LAYERS.tsv', 'which parts of the program ran, at the date in column as_of'),
]
REQUIRED = {f[1] for f in FILES if (f[2].startswith(R) and 'not_reported' not in f[2]) or 'satDNA_library' in f[1]}
CLASS = {'gene_array': 'genes in tandem (5S rRNA, tRNA, snRNA ...)', 'monomer_satellite': 'tandem arrays of one repeat unit', 'compound_module': 'repeats built of several elements',
         'motif_tract': 'simple repeats, (motif)n', 'unresolved': 'tandem repeats whose class the evidence does not settle'}


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def put(src, dst, mode):
    if mode == 'link': os.link(src, dst); return 'hard link'
    shutil.copy2(src, dst); return 'copy'


def can_link(src, folder):
    """one small real link is tried; it stays as a hidden file name in the folder only when the link worked"""
    try: os.link(src, os.path.join(folder, '.link_test')); return True
    except OSError: return False


def mask(fasta, bed, out, how):
    """fasta with the intervals of the BED in lower case (soft) or as N (hard) -> (masked bp, bp)"""
    iv = {}
    with open(bed, encoding='utf-8') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if len(f) >= 3 and f[1].isdigit(): iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    seen = set(); n = tot = 0

    def flush(name, parts, fo):
        s = bytearray(b''.join(parts)); end = k = 0; seen.add(name)
        for a, b in sorted(iv.get(name, [])):
            if b > len(s): sys.exit(f'!! {name}:{a}-{b} is outside the sequence ({len(s)} bp): the FASTA is not the genome of this run')
            s[a:b] = bytes(s[a:b]).lower() if how == 'soft' else b'N' * (b - a); k += max(0, b - max(a, end)); end = max(end, b)
        for i in range(0, len(s), 80): fo.write(s[i:i + 80] + b'\n')
        return k, len(s)
    with open(fasta, 'rb') as fi, open(out, 'wb') as fo:
        name, parts = None, []
        for l in fi:
            if l.startswith(b'>'):
                if name is not None: k, t = flush(name, parts, fo); n += k; tot += t
                name, parts = l[1:].split()[0].decode(), []; fo.write(l.rstrip(b'\r\n') + b'\n')
            else: parts.append(l.strip())
        if name is not None: k, t = flush(name, parts, fo); n += k; tot += t
    if set(iv) - seen: sys.exit(f'!! sequences of the annotation are not in the FASTA: {sorted(set(iv) - seen)[:5]}')
    return n, tot


def readme(out, run, genomes, rows, masked, tm):
    L = ['# SatChain results', '', f'Genomes: {", ".join(genomes)}. Made on {datetime.date.today():%d %b %Y} from the finished report of one run. Every result file here is a file of that run, unchanged.', '', '## Where to start', '',
         '| You want | Open |', '|---|---|', '| how much of the genome is satellite DNA | `1_summary/<genome>.satDNA.sum` |', '| the repeats in a genome browser | `2_annotation/<genome>.satDNA.features.gff3` |',
         '| a RepeatMasker-style file, each base once | `3_each_base_once/<genome>.satDNA.exclusive_view.out` |', '| the repeat sequences | `4_libraries/satDNA_library.fa` |', '| one family, its bp and copies | `5_tables/<genome>.satDNA.families.tsv` |',
         '| one array, its unit and identity | `6_details/<genome>.array_catalogue.tsv` |', '', '## Result', '', '| Class | Meaning | ' + ' | '.join(f'{g}, Mb (% of assembly without N)' for g in genomes) + ' |', '|---|---|' + '---|' * len(genomes)]
    S = {}
    for g in genomes:
        with open(os.path.join(run, R, f'{g}.satDNA.sum.tsv'), encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'):
                if r['table'] == 'exclusive': S[g, r['category']] = f'{int(r["bp"]) / 1e6:.2f} ({float(r["pct_of_assembly_without_N"]):.2f}%)'
    for c in list(CLASS) + ['all_categories']: L.append(f'| {"**all**" if c == "all_categories" else c} | {CLASS.get(c, "")} | ' + ' | '.join(S.get((g, c), '') for g in genomes) + ' |')
    L += ['', 'Each base is counted once here. A base in several classes goes to the first class of the list, from top to bottom; this order is a choice, not a measurement. The same numbers without this rule are in the first table of each `.sum` file.', '',
          '## Good to know', '', '- Nothing was masked or removed before the search. Overlap with transposable elements is reported in its own column, not subtracted.',
          '- E elements are short sequences inside simple-repeat tracts. They are on their own line of the summary and are not added to the sum.', '- The class "unresolved" is a result: the evidence does not settle the class. It does not mean "no repeat".',
          '- GFF3 and `.out` positions start at 1; BED positions start at 0.', '- `7_run/LAYER_STATUS.tsv` shows the parts of the program that were not run or failed, at the date in its column `as_of`.']
    if any(r[3] == 'hard link' for r in rows): L.append('- **Copy a file before you edit it.** The files here are links to the files of the run: a change here changes the run too.')
    L += ['', '## Compared with EDTA', '', '| EDTA | Here |', '|---|---|', '| `.TEanno.sum` | `1_summary/<genome>.satDNA.sum` |', '| `.TEanno.gff3` | `2_annotation/<genome>.satDNA.features.gff3` |', '| RepeatMasker `.out` | `3_each_base_once/<genome>.satDNA.exclusive_view.out` |',
          '| `.TElib.fa` | `4_libraries/satDNA_library.fa` |', '| masked genome | ' + ('; '.join(f'`3_each_base_once/{g}.satDNA.masked.fa` ({a:,} bp masked)' for g, a in masked) if masked else 'not made; run `results_folder.py` with `--mask soft`') + ' |', '', '## All files', '', '| File | What it is |', '|---|---|']
    L += [f'| `{r[0]}` | {"ABSENT in this run. " if r[3] == "ABSENT" else ""}{r[5]} |' for r in rows]
    L += ['| `7_run/TIME_*` | time per step and per script |', '| `MANIFEST.tsv` | source, size and sha256 of every file |', '', f'Time of the run: {tm[2] / 60:.1f} hours of clock time over {tm[0]} steps; CPU time recorded for {tm[3]} of {tm[1]} units (`7_run/TIME_SUMMARY.md`).']
    with open(os.path.join(out, 'README.md'), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(L) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--out'); ap.add_argument('--genomes', nargs='*'); ap.add_argument('--mode', choices=['auto', 'link', 'copy'], default='auto'); ap.add_argument('--archive-old', action='store_true'); ap.add_argument('--mask', choices=['none', 'soft', 'hard'], default='none')
    a = ap.parse_args(); run = os.path.abspath(a.run); out = os.path.abspath(a.out or os.path.join(run, 'RESULTS')); dn = os.path.join(run, R, 'DONE.json')
    if not os.path.isfile(dn): sys.exit(f'!! {dn} is absent: the report of this run is not finished. Nothing was written.')
    with open(dn, encoding='utf-8') as fh: done = json.load(fh)
    size = {o['file']: o['bytes'] for o in done['outputs']}; G = a.genomes or sorted(f[:-len('.satDNA.sum')] for f in size if f.endswith('.satDNA.sum')); todo, bad = [], []
    for d, name, src, what in FILES:
        for g in (G if '{g}' in name else ['']):
            n, s = name.replace('{g}', g), src.replace('{g}', g); p = os.path.join(run, s); ex = os.path.isfile(p); b = os.path.basename(s)
            if not ex and name in REQUIRED: bad.append(f'absent: {s}')
            if ex and s.startswith(R + '/') and b in size and size[b] != os.path.getsize(p): bad.append(f'changed since the report was finished: {s}')
            todo.append((d, n, s, p if ex else '', what))
    if bad: sys.exit('!! nothing was written:\n   ' + '\n   '.join(bad))
    if os.path.isdir(out) and os.listdir(out) and a.archive_old: old = f'{out}_superseded_{datetime.datetime.now():%Y%m%d_%H%M%S}'; os.rename(out, old); print(f'the folder of before is now {old}')
    if os.path.isdir(out) and os.listdir(out): sys.exit(f'!! {out} is not empty. Give a new --out; nothing is overwritten.')
    fas = {}
    if a.mask != 'none':
        fas = {i['genome']: i['path'][:-4] for i in done['inputs'] if str(i.get('path', '')).endswith('.fai')}; miss = [g for g in G if not os.path.isfile(fas.get(g, ''))]
        if miss: sys.exit(f'!! --mask: no genome FASTA for {miss}. Nothing was written.')
        os.makedirs(out, exist_ok=True); need = sum(os.path.getsize(fas[g]) for g in G) * 1.2
        if shutil.disk_usage(out).free < need: sys.exit(f'!! --mask needs {need / 1e9:.1f} GB free on the drive of {out}. No file was written.')
    mode = a.mode; os.makedirs(out, exist_ok=True); need = sum(os.path.getsize(x[3]) for x in todo if x[3])
    if mode != 'copy':
        ok = can_link(next(x[3] for x in todo if x[3]), out)
        if not ok and mode == 'link': sys.exit(f'!! the drive of {out} cannot link to the files of the run. --mode copy would need {need / 1e9:.1f} GB. No file was written.')
        mode = 'link' if ok else 'copy'
    if mode == 'copy' and shutil.disk_usage(out).free < 3 * need: sys.exit(f'!! copies need {need / 1e9:.1f} GB and only {shutil.disk_usage(out).free / 1e9:.1f} GB is free on the drive of {out} (three times the size is asked for). No file was written.')
    print(f'{"links, no extra space" if mode == "link" else f"copies, {need / 1e9:.2f} GB"}', flush=True); rows = []; masked = []
    for d, n, s, p, what in todo:
        os.makedirs(os.path.join(out, d), exist_ok=True); q = os.path.join(out, d, n)
        if not p: rows.append([f'{d}/{n}', s, '', 'ABSENT', '', what]); continue
        how = put(p, q, mode); h = sha(q)
        if how == 'copy' and h != sha(p): sys.exit(f'!! the copy of {s} differs from its source')
        rows.append([f'{d}/{n}', s, os.path.getsize(q), how, h, what])
    for g in G if a.mask != 'none' else []:
        n = f'3_each_base_once/{g}.satDNA.masked.fa'; q = os.path.join(out, n); m, t = mask(fas[g], os.path.join(run, R, f'{g}.satDNA.exclusive_view.bed'), q, a.mask); masked.append((g, m))
        rows.append([n, fas[g], os.path.getsize(q), f'made here ({a.mask} mask, {m} of {t} bp)', sha(q), f'the genome with satellite DNA {"in lower case" if a.mask == "soft" else "as N"}'])
    tm = timing_report.write(run, os.path.join(out, '7_run')); readme(out, run, G, rows, masked, tm)
    with open(os.path.join(out, 'MANIFEST.tsv'), 'w', encoding='utf-8', newline='\n') as fh: fh.write('file\tsource_in_run\tbytes\thow\tsha256\tdescription\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
    print(f'{out}: {sum(r[3] != "ABSENT" for r in rows)} files, {sum(r[3] == "ABSENT" for r in rows)} absent; ' + ', '.join(f'{k} {sum(r[3] == k for r in rows)}' for k in ('hard link', 'copy')))


if __name__ == '__main__': main()
