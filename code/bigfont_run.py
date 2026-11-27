"""bigfont_run.py (2026-11-21; author: fonts too small, bars too long): re-render any figure script with larger text and a re-flowed layout,
without editing the script. Before each savefig: every text artist (titles, labels, ticks, legends, annotations) is scaled by FONT x, the
figure is shrunk to WIDTH inches wide (same aspect, so bars get shorter relative to the text), and matplotlib's constrained layout re-flows
the panels; scripts that call tight_layout / subplots_adjust are handled by switching the engine just before saving.
usage: bigfont_run.py <figure script> [script arguments ...]   (env BIGFONT=1.6, BIGWIDTH=8.3)"""
import os, sys, runpy
import matplotlib
matplotlib.use('Agg')
import matplotlib.figure as mf
FONT = float(os.environ.get('BIGFONT', '1.6')); WIDTH = float(os.environ.get('BIGWIDTH', '8.3'))
_orig = mf.Figure.savefig


def _big(self, *a, **k):
    if not getattr(self, '_bigfont_done', False):
        w, h = self.get_size_inches()
        if w > WIDTH: self.set_size_inches(WIDTH, h * WIDTH / w)
        for t in self.findobj(matplotlib.text.Text):
            try: t.set_fontsize(t.get_fontsize() * FONT)
            except Exception: pass
        try:
            self.set_layout_engine('constrained')
        except Exception:
            pass
        self._bigfont_done = True
    k.setdefault('bbox_inches', 'tight')
    return _orig(self, *a, **k)


mf.Figure.savefig = _big
script = sys.argv[1]; sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name='__main__')
