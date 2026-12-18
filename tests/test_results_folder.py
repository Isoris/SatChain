#!/usr/bin/env python3
"""test_results_folder.py (2026-12-18): the results folder and the time report, on a synthetic run (no pipeline data; seconds). The toy run
(a few kB) stays in the temp folder; its place is printed."""
import csv, json, os, subprocess, sys, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(ROOT, 'code'))
import results_folder as RF
RES = []


def ok(n, c, i=''): RES.append(bool(c)); print(('PASS  ' if c else 'FAIL  ') + n + ('' if c else f'   <<< {str(i)[-900:]}'))
def w(p, t):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write(t)
def read(p):
    with open(p, encoding='utf-8') as fh: return fh.read()
def tab(p): return list(csv.DictReader(read(p).splitlines(), delimiter='\t'))


def toy(T, absent=(), no_done=False):
    run = f'{T}/run'; rep = f'{run}/satdna_report'
    for d, n, s, _ in RF.FILES:
        for g in ('A', 'B') if '{g}' in n else ('',):
            if s not in absent: w(f'{run}/{s.replace("{g}", g)}', f'{s} {g}\n')
    for g, k in (('A', 1), ('B', 2)):
        w(f'{rep}/{g}.satDNA.sum.tsv', '# c\ngenome\ttable\tcategory\tbp\tpct_of_assembly_without_N\n' + f'{g}\tunion\tmotif_tract\t999\t9\n{g}\texclusive\tmotif_tract\t{k}500000\t{k}.5\n{g}\texclusive\tall_categories\t{k}500000\t{k}.5\n')
        w(f'{rep}/{g}.satDNA.exclusive_view.bed', '# head\nc1\t2\t5\tx\nc1\t4\t7\tx\nc2\t0\t1\tx\n'); w(f'{T}/{g}.fa', '>c1 desc\nACGTACG\nTAC\n>c2\nGGG\n'); w(f'{T}/{g}.fa.fai', 'x')
    if not no_done: w(f'{rep}/DONE.json', json.dumps(dict(outputs=[dict(file=f, bytes=os.path.getsize(f'{rep}/{f}')) for f in os.listdir(rep)], inputs=[dict(genome=g, path=f'{T}/{g}.fa.fai') for g in 'AB'])))
    w(f'{run}/logs/done/s1.A.json', json.dumps(dict(stage='s1', unit='A', finished='2026-12-01 00:00:00', minutes=30.0, run_id='r1')))
    w(f'{run}/logs/done/s2.A.json', json.dumps(dict(stage='s2', unit='A', finished='2026-12-18 00:00:00', minutes=10.0, seconds=600, run_id='r2', measured=dict(cpu_seconds=660, command_seconds=600, cores_used=1.1, peak_rss_mb=50))))
    h = 'run_id stage unit command_no script role processes wall_seconds cpu_seconds cores_used peak_rss_mb read_mb write_mb cpu_source script_sha256'.split(); v = dict(run_id='r2', stage='s2', unit='A', command_no='1', script='x.py', role='main', processes='1', wall_seconds='600', cpu_seconds='660')
    w(f'{run}/logs/receipts/RUN_RECEIPT_r2_scripts.tsv', '\t'.join(h) + '\n' + '\t'.join(v.get(c, '') for c in h) + '\n'); return run, rep


def main():
    T = tempfile.mkdtemp(prefix='satchain_test_results_').replace('\\', '/'); run, rep = toy(T, absent=('merge/locus_table.tsv',))
    def go(run, *a): r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(ROOT, 'code', 'results_folder.py'), '--run', run, *a], capture_output=True, text=True, encoding='utf-8'); return r.returncode, r.stdout + r.stderr
    rc, out = go(run, '--out', f'{T}/L'); man = tab(f'{T}/L/MANIFEST.tsv') if rc == 0 else []
    ok('link mode: all files there, the absent one named', rc == 0 and [r['file'] for r in man if r['how'] == 'ABSENT'] == ['6_details/locus_table.tsv'] and 'ABSENT in this run' in read(f'{T}/L/README.md'), out)
    ok('hard links are the same file as in the run', any(r['how'] == 'hard link' for r in man) and all(os.path.samefile(f'{T}/L/{r["file"]}', f'{run}/{r["source_in_run"]}') for r in man if r['how'] == 'hard link'))
    ok('checksums of the manifest are right', man and all(RF.sha(f'{T}/L/{r["file"]}') == r['sha256'] for r in man if r['sha256']))
    md = read(f'{T}/L/README.md'); ok('README numbers: exclusive table, both genomes', '| 1.50 (1.50%) | 2.50 (2.50%) |' in md, md); ok('README warns that links are the files of the run', 'Copy a file before you edit it' in md)
    st = tab(f'{T}/L/7_run/TIME_BY_STEP.tsv'); ok('time report: the old step has blank CPU, the new step 11 CPU minutes', [(r['stage'], r['minutes'], r['cpu_minutes']) for r in st] == [('s1', '30.0', ''), ('s2', '10.0', '11.0')], st)
    ok('time report: one-core step named; script row there', '- s2: 10 min, 1.1 cores' in read(f'{T}/L/7_run/TIME_SUMMARY.md') and 'x.py' in read(f'{T}/L/7_run/TIME_BY_SCRIPT.tsv'))
    rc, out = go(run, '--out', f'{T}/L'); ok('a folder with files is never overwritten', rc != 0 and 'not empty' in out, out)
    rc, out = go(run, '--out', f'{T}/C', '--mode', 'copy', '--mask', 'soft'); ok('copy mode: independent files', rc == 0 and not os.path.samefile(f'{T}/C/1_summary/A.satDNA.sum', f'{rep}/A.satDNA.sum') and 'Copy a file before' not in read(f'{T}/C/README.md'), out)
    ok('soft mask: right bases, overlap counted once', read(f'{T}/C/3_each_base_once/A.satDNA.masked.fa') == '>c1 desc\nACgtacgTAC\n>c2\ngGG\n' and 'soft mask, 6 of 13 bp' in read(f'{T}/C/MANIFEST.tsv'), read(f'{T}/C/3_each_base_once/A.satDNA.masked.fa'))
    rc, out = go(run, '--out', f'{T}/H', '--mask', 'hard', '--genomes', 'A'); ok('hard mask; one genome only', rc == 0 and read(f'{T}/H/3_each_base_once/A.satDNA.masked.fa') == '>c1 desc\nACNNNNNTAC\n>c2\nNGG\n' and not os.path.exists(f'{T}/H/1_summary/B.satDNA.sum'), out)
    rc, out = go(run, '--out', f'{T}/H', '--archive-old'); ok('--archive-old: the old folder is renamed, the new one is complete', rc == 0 and any(x.startswith('H_superseded_') for x in os.listdir(T)) and os.path.exists(f'{T}/H/1_summary/B.satDNA.sum'), out)
    import unittest.mock as um
    with um.patch.object(RF.os, 'link', side_effect=OSError('exFAT')), um.patch.object(sys, 'argv', ['x', '--run', run, '--out', f'{T}/N', '--mode', 'link']):
        try: RF.main(); msg = ''
        except SystemExit as e: msg = str(e)
    ok('a drive without links: --mode link is refused and says what copies would need', 'cannot link' in msg and 'GB' in msg and not os.listdir(f'{T}/N'), msg)
    full = type('U', (), dict(free=10))()
    with um.patch.object(RF.os, 'link', side_effect=OSError('exFAT')), um.patch.object(RF.shutil, 'disk_usage', return_value=full), um.patch.object(sys, 'argv', ['x', '--run', run, '--out', f'{T}/N']):
        try: RF.main(); msg = ''
        except SystemExit as e: msg = str(e)
    ok('auto, no links, full drive: refused before any copy', 'is free on the drive' in msg and not os.listdir(f'{T}/N'), msg)
    w(f'{rep}/A.satDNA.counts.tsv', 'changed\n'); rc, out = go(run, '--out', f'{T}/X'); ok('a report file changed after the report: refused, nothing written', rc != 0 and 'A.satDNA.counts.tsv' in out and not os.path.exists(f'{T}/X'), out)
    r2, _ = toy(f'{T}/t2', no_done=True); rc, out = go(r2, '--out', f'{T}/X'); ok('unfinished report: refused', rc != 0 and 'not finished' in out and not os.path.exists(f'{T}/X'), out)
    r3, _ = toy(f'{T}/t3', absent=('satlib_labels/satDNA_library.fa',)); rc, out = go(r3, '--out', f'{T}/X'); ok('a required file is absent: refused and named', rc != 0 and 'satDNA_library.fa' in out and not os.path.exists(f'{T}/X'), out)
    bad = len(RES) - sum(RES); print(f'\n{"ALL PASS" if not bad else "FAILED"}: {sum(RES)} of {len(RES)} checks (toy run {T})'); return int(bool(bad))


if __name__ == '__main__': sys.exit(main())
