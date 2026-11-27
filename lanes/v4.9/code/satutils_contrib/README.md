# satutils_contrib

Reusable functions written by other scripts or agents, one file per contributor (`<prefix>_utils.py`), merged into `code/satutils/` after review.

Rules
- One file per contributor. Never edit another contributor's file or anything in `code/satutils/`.
- Functions only: no project paths, no reading of fixed files at import, no plotting side effects. Inputs and outputs are plain sequences, numpy arrays, lists or dicts.
- Every function has a docstring that says what it detects or computes, its inputs, its outputs and its thresholds with their defaults.
- A DETECTOR returns rows for a table, with these columns first, then its own: `detector`, `genome`, `locus`, `chrom`, `start0`, `end`, `item` (what was found, a short name), `count`, `frequency` (per unit / per copy / share, say which in the docstring), `confidence` (a number or `clear` / `weak`), `evidence` (the measured quantities, `key=value;key=value`).
- A small test at the bottom of the file under `if __name__ == '__main__':` on made-up input with a known answer.
- Use what is already in `code/satutils/` (`seq`, `io`, `positions`, `versions`, `trees`, `paint`, `plot`; tests: `python -E -P code/satutils/test_satutils.py`) instead of copying it.
