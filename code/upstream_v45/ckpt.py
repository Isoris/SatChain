#!/usr/bin/env python3
"""
ckpt.py  (v4.5.1; A30 execution governance, X15 checkpointed export)

Content-bound checkpoints for run_all.sh. A step's `.state/<n>.done` file holds a
JSON fingerprint of the script that produced it, the input files it consumed
(content hash), its parameters and the tool versions. A step is skipped on
resume only if the stored fingerprint equals the current one; a changed script,
input or parameter invalidates the checkpoint of that step (and, because its
outputs are the inputs of later steps, theirs too). This replaces
existence-only `.done` markers.

  ckpt.py fp      --script S [--input F ...] [--param K=V ...]      -> JSON on stdout
  ckpt.py check   --state .state/N.done --fp JSON                   -> exit 0 if match
  ckpt.py write   --state .state/N.done --fp JSON
  ckpt.py ledger  --path task_ledger.tsv --step N --label L --status S --fp JSON --seconds T
  ckpt.py done    --out OUTDIR [--manifest run_manifest.tsv]        -> done.json (written LAST)

Files > 200 MB are hashed by size + 4 MB head + 4 MB tail (labelled 'sampled:')
so that resuming on a 1 Gb genome does not cost a full re-read per step.
"""
import argparse, collections, datetime, hashlib, json, os, subprocess, sys


def file_hash(p, limit=200 * 1024 * 1024):
    if not os.path.exists(p):
        return 'MISSING'
    h = hashlib.sha256(); n = os.path.getsize(p)
    with open(p, 'rb') as fh:
        if n <= limit:
            for b in iter(lambda: fh.read(4 << 20), b''): h.update(b)
            return h.hexdigest()
        h.update(str(n).encode()); h.update(fh.read(4 << 20))
        fh.seek(-(4 << 20), 2); h.update(fh.read(4 << 20))
    return 'sampled:' + h.hexdigest()


def tool_versions():
    out = {}
    for name, cmd in (('trf', ['trf', '-v']), ('stringdecomposer', ['stringdecomposer', '--version'])):
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
            out[name] = (r.stdout + r.stderr).strip().splitlines()[0][:80] if (r.stdout + r.stderr).strip() else 'unknown'
        except Exception:
            out[name] = 'absent'
    out['python'] = sys.version.split()[0]
    return out


def fingerprint(a):
    # inputs are keyed by basename (stable across machines); when two inputs
    # share a basename the key gets a short hash of the full path (audit #15)
    names = collections.Counter(os.path.basename(p) for p in a.input)
    def key(p):
        b = os.path.basename(p)
        return b if names[b] == 1 else f'{b}@{hashlib.sha256(os.path.abspath(p).encode()).hexdigest()[:8]}'
    fp = {'script': file_hash(a.script),
          'inputs': {key(p): file_hash(p) for p in a.input},
          'params': dict(kv.split('=', 1) for kv in a.param),
          'tools': tool_versions()}
    fp['digest'] = hashlib.sha256(json.dumps(fp, sort_keys=True).encode()).hexdigest()
    return fp


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    f = sub.add_parser('fp'); f.add_argument('--script', required=True)
    f.add_argument('--input', action='append', default=[]); f.add_argument('--param', action='append', default=[])
    c = sub.add_parser('check'); c.add_argument('--state', required=True); c.add_argument('--fp', required=True)
    w = sub.add_parser('write'); w.add_argument('--state', required=True); w.add_argument('--fp', required=True)
    l = sub.add_parser('ledger'); l.add_argument('--path', required=True); l.add_argument('--step', required=True)
    l.add_argument('--label', required=True); l.add_argument('--status', required=True)
    l.add_argument('--fp', required=True); l.add_argument('--seconds', default='NA')
    d = sub.add_parser('done'); d.add_argument('--out', required=True); d.add_argument('--manifest', default='run_manifest.tsv')
    a = ap.parse_args()

    if a.cmd == 'fp':
        print(json.dumps(fingerprint(a), sort_keys=True))
    elif a.cmd == 'check':
        if not os.path.exists(a.state): sys.exit(1)
        try:
            old = json.load(open(a.state))
        except Exception:
            sys.exit(1)      # legacy empty marker: not content-bound -> rerun
        sys.exit(0 if old.get('digest') == json.loads(a.fp).get('digest') else 1)
    elif a.cmd == 'write':
        fp = json.loads(a.fp); fp['completed_utc'] = datetime.datetime.utcnow().isoformat() + 'Z'
        tmp = a.state + '.partial'
        with open(tmp, 'w') as fh: json.dump(fp, fh, sort_keys=True, indent=1)
        os.replace(tmp, a.state)
    elif a.cmd == 'ledger':
        new = not os.path.exists(a.path)
        with open(a.path, 'a') as fh:
            if new: fh.write('step\tlabel\tstatus\tutc\tseconds\tfingerprint_digest\n')
            fh.write(f'{a.step}\t{a.label}\t{a.status}\t{datetime.datetime.utcnow().isoformat()}Z\t'
                     f'{a.seconds}\t{json.loads(a.fp).get("digest", "NA")}\n')
    elif a.cmd == 'done':
        man = os.path.join(a.out, a.manifest)
        state = os.path.join(a.out, '.state')
        steps = sorted(x[:-5] for x in os.listdir(state) if x.endswith('.done')) if os.path.isdir(state) else []
        rec = {'status': 'DONE', 'utc': datetime.datetime.utcnow().isoformat() + 'Z',
               'run_manifest_sha256': file_hash(man) if os.path.exists(man) else 'MISSING',
               'steps_completed': steps, 'outdir': os.path.abspath(a.out)}
        tmp = os.path.join(a.out, 'done.json.partial')
        with open(tmp, 'w') as fh: json.dump(rec, fh, indent=1, sort_keys=True)
        os.replace(tmp, os.path.join(a.out, 'done.json'))


if __name__ == '__main__':
    main()
