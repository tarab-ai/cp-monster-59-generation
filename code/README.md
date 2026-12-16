# Code

Run every script from this `code/` folder (paths inside are relative to it).

## Inputs not redistributed here
- `data/monster/ctbllib/`: the GAP character table library CTblLib 1.3.11 by Thomas Breuer,
  `ctbllib-1.3.11.tar.gz` from https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/
  (SHA-256 f201e9da571c681a7bbfb1e4683bdb2c80a23b005099ed0453521f59cb443434), extracted there.
  The Monster's table is `ctbllib-1.3.11/data/ctomonst.tbl`.
- `lit/monster59/`: the arXiv HTML of 2607.28900 and the words of its Figure 1
  (`figure1_extracted.txt`), the authors' data `monster_59_29_generators.json`
  (github.com/alunik/59-29), and the ATLAS v3 page for M (`atlas-v3-M.html`).
  `data/monster/m59_words.json` holds the four words y, n, t, w as extracted.

## Programs (mmgroup 1.0.8 for the first three; mpmath for m59_table)
- `m59_verify.py`: orders and relations of y, n, t, w; the 29 products y·t·n^i; the PSL2(59) matrix check.
- `m59_classes.py`: the character of degree 196883 on powers of t, w, t·w and others (classes 2B, 3A, 6C).
- `m59_witness.py`: the explicit 2A and 2B generating partners of y.
- `m59_table.py`: reads the character table of M from ctbllib, checks orthogonality, computes the
  class multiplication coefficients ξ(2X, K, 59A) and ξ(2X, 2Y, 29A); writes `data/monster/*.json`.
- `m59_maxes.py`: the maximal-subgroup lists (ctbllib 1.3.11 and ATLAS v3) and which orders 59 divides.
- `m59_spread.py`: the permutation character on 59:29, σ(M, 59A) and the spread bounds.
- `independent/mtab.py` (argument: path to `ctomonst.tbl`) and `independent/mmcheck.py`
  (arguments: the authors' JSON and the Figure 1 extract): a second reading of the table and a
  second mmgroup check, written independently of the scripts above and sharing no code with them.

Each `.out` file is the output of the script of the same name.
