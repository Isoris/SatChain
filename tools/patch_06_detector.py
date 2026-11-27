"""patch_06_detector.py: the independent tandem detector (underdetected_detector.py) becomes a declared stage: it is the producer of the
detector scan that the E module stage reads and from which the step-03 seed tables were derived by hand on 2026-11-21."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch
p = Patch('underdetected_detector.py')
p.rep("    sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code'); from satutils import io",
      "    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from satutils import io; import sc5, gzip", 'PATH: satutils from the tree; config access')
p.rep("    fa = io.Fasta(FASTA.format(G=G)); t0 = time.time()", "    fa = io.Fasta(sc5.fasta(G)); t0 = time.time()", 'PATH: genome FASTA from config')
p.rep("    with open(out, 'w', newline='\\n') as fh:", "    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)\n    with (gzip.open(out, 'wt', newline='\\n') if out.endswith('.gz') else open(out, 'w', newline='\\n')) as fh:",
      'output may be written gzipped (the E module stage reads detector_scan_<G>.tsv.gz)')
p.save()
