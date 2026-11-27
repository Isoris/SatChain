"""sm01_source_audit.py (2026-11-23): READ-ONLY source audit for the all-loci supermatrix lane.
Writes RESULTS/source_manifest.tsv: path, role, version / approval status, size, mtime, md5, data rows (header and '#' lines excluded),
columns, first header fields. Large files are streamed (md5 + line count in one pass, 8 MB chunks). Nothing outside this lane is written.
usage: python -I sm01_source_audit.py   (no arguments)"""
import os, hashlib, gzip, datetime, glob

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(LANE, 'RESULTS')
X = V9 + '/extras'
ANN = 'F:/data/fClaHyb_func_annotation_v1.0'

ARCH_STATUS = 'v4.9 architecture of record (architecture_v49, 2026-11-20; v4.9 coordinates; v4.9b stopped at gdefs)'
CAT_STATUS = 'v4.9 catalogue / runs of record (run/cat59, 2026-11-20)'
DEF_STATUS = 'v4.9 family definitions (denovo_final_v49)'
S03_STATUS = 'v4.9 step-03 monomer copies (streamed)'
EXP_E = 'exploratory lane (v4 E catalogue; pending v4.9b + validated models)'
EXP_T = 'exploratory lane (thursday multiscale; v4.9 coordinates)'
TEI = 'TE identity check lane (proposals not applied to EDTA files)'
B_AUDIT = 'v4.9b gdefs audit / pilot (chain stopped at gdefs; not of record)'
GAPS = 'assembly gap bed (fClaHyb_func_annotation_v1.0)'


def sources():
    S = []
    for p in sorted(glob.glob(V9 + '/architecture_v49/*.tsv')) + [V9 + '/architecture_v49/profile_windows.tsv.gz',
                                                                  V9 + '/architecture_v49/PROVENANCE.txt', V9 + '/architecture_v49/METHODS_architecture_classes.md']:
        S.append((p, 'architecture_v49', ARCH_STATUS))
    for p in sorted(glob.glob(V9 + '/architecture_v49/monomer_graph/*.tsv')):
        S.append((p, 'architecture_v49 monomer graph', ARCH_STATUS))
    for p in sorted(glob.glob(V9 + '/run/cat59/*.tsv')) + sorted(glob.glob(V9 + '/run/cat59/*.bed')):
        S.append((p, 'catalogue cat59', CAT_STATUS))
    for p in sorted(glob.glob(V9 + '/run/runs_of_record/*.tsv')) + sorted(glob.glob(V9 + '/run/runs_of_record/*/*.tsv')):
        S.append((p, 'runs_of_record', CAT_STATUS))
    S.append((V9 + '/run/NUMBERS_v49.tsv', 'numbers of record', CAT_STATUS))
    S.append((V9 + '/RUNBOOK_v49.md', 'runbook', 'v4.9 runbook'))
    for G in ('Gar', 'Mac'):
        for p in sorted(glob.glob(f'{V9}/denovo_final_v49/{G}/*.tsv')):
            S.append((p, 'denovo_final_v49', DEF_STATUS))
        for p in (f'{V9}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', f'{V9}/new03_{G}/03_monomer_copies.tsv',
                  f'{V9}/out/fClaHyb_{G}_satellites/03_array_status.tsv', f'{V9}/new03_{G}/03_array_status.tsv',
                  f'{V9}/out/fClaHyb_{G}_satellites/02_satellite_arrays.tsv'):
            S.append((p, 'step-03 tables', S03_STATUS))
        for p in (f'{ANN}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.gaps.fromFASTA.bed',
                  f'{ANN}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.gaps.detgaps.bed'):
            S.append((p, 'assembly gaps', GAPS))
    S.append(('F:/data/satellite_FISH/FISH_SHARE_2026-10-27/13_GENOME/fClaHyb_Gar_LG.gaps.detgaps.bed', 'assembly gaps (located copy; the annotation-folder Gar detgaps.bed read by array_architecture.py is no longer at that path; not verified as the same file)', GAPS))
    for p in sorted(glob.glob(X + '/E_period_modules_2026-11-23/RESULTS/*.tsv*')):
        S.append((p, 'E_period_modules', EXP_E))
    for p in sorted(glob.glob(X + '/E_hierarchy_E71_2026-11-23/RESULTS/*.tsv*')) + [X + '/E_hierarchy_E71_2026-11-23/RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt']:
        S.append((p, 'E_hierarchy_E71', EXP_E))
    for p in sorted(glob.glob(X + '/TE_identity_check_2026-11-22/*.tsv')):
        S.append((p, 'TE_identity_check', TEI))
    for p in sorted(glob.glob(X + '/thursday_multiscale_2026-11-23/RESULTS/*.tsv*')):
        S.append((p, 'thursday_multiscale', EXP_T))
    for G in ('Gar', 'Mac'):
        S.append((f'{V9}/run/gdefs_audit_2026-11-22/LOST_NAMES_{G}_2026-11-22.tsv', 'gdefs audit (v4.9b crosswalk)', B_AUDIT))
    S.append((f'{V9}/run/gdefs_decisions_pilot_2026-11-23/RESULTS/NAME_CROSSWALK_v49b_2026-11-23.tsv', 'gdefs pilot (v4.9b crosswalk)', B_AUDIT))
    return S


def audit(p):
    h = hashlib.md5(); n_lines = 0; n_comment = 0; header = ''; first = True; ncol = 0
    op = gzip.open if p.endswith('.gz') else open
    tail = b''
    with op(p, 'rb') as fh:
        while True:
            b = fh.read(8 << 20)
            if not b: break
            if not p.endswith('.gz'): h.update(b)
            data = tail + b; lines = data.split(b'\n'); tail = lines.pop()
            for l in lines:
                if l.startswith(b'#'): n_comment += 1; continue
                if first and not p.endswith('.bed'):
                    header = l.decode('utf-8', 'replace').rstrip('\r'); ncol = header.count('\t') + 1; first = False; continue
                if l.strip(): n_lines += 1
        if tail.strip() and not tail.startswith(b'#'): n_lines += 1
    if p.endswith('.gz'):
        h = hashlib.md5()
        with open(p, 'rb') as fh:
            for b in iter(lambda: fh.read(8 << 20), b''): h.update(b)
    if p.endswith('.bed') and n_lines:
        with open(p) as fh: ncol = fh.readline().count('\t') + 1
    return h.hexdigest(), n_lines, n_comment, ncol, header


def main():
    os.makedirs(RES, exist_ok=True)
    out = []
    for p, role, status in sources():
        if not os.path.exists(p):
            out.append([p, role, status, 'MISSING', '', '', '', '', '', '', '']); print('MISSING', p, flush=True); continue
        st = os.stat(p)
        is_tab = p.endswith(('.tsv', '.tsv.gz', '.bed'))
        if is_tab:
            md5, n, nc, ncol, hdr = audit(p)
        else:
            h = hashlib.md5()
            with open(p, 'rb') as fh:
                for b in iter(lambda: fh.read(8 << 20), b''): h.update(b)
            md5, n, nc, ncol, hdr = h.hexdigest(), '', '', '', ''
        out.append([p, role, status, 'present', st.st_size, datetime.datetime.fromtimestamp(st.st_mtime).strftime('%Y-%m-%d %H:%M'),
                    md5, n, nc, ncol, ' '.join(hdr.split('\t')[:8])])
        print(len(out), p, n, flush=True)
    with open(os.path.join(RES, 'source_manifest.tsv'), 'w', newline='\n') as fh:
        fh.write('# source_manifest (supermatrix_all_loci_2026-11-23): read-only audit, generated ' + datetime.datetime.now().strftime('%Y-%m-%d %H:%M') +
                 '; data_rows = non-empty lines excluding the header line and lines starting with #; .bed has no header; md5 of the file bytes (gz: compressed bytes).\n')
        fh.write('\t'.join(['path', 'role', 'version_status', 'presence', 'bytes', 'mtime', 'md5', 'data_rows', 'comment_lines', 'n_columns', 'header_first8']) + '\n')
        for r in out: fh.write('\t'.join(map(str, r)) + '\n')


if __name__ == '__main__':
    main()
