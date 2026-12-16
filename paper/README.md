# Paper: Generating the Monster with an element of order 59: an independent check, and consequences for three published results

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources
- Working notes: claude-thinking-space notes 335 and 336 (16 Dec 2026), code/monster/m59_*.py.
- Review: claude-thinking-space reports/review-monster-2026-12-16.md, with its own programs (here `code/independent/`).
- Character table: CTblLib 1.3.11 (Breuer), `ctomonst.tbl`. Group computations: mmgroup 1.0.8 (Seysen).

## Additions not in the notes
- The Theorem and the spread bound are credited to Breuer's CTblLib manual §11.4-2 (2025), found by the review; note 336 had claimed them as new.
- The (2B,3B) pair is credited to Wilson's Hurwitz generators (2001). The review had said the ATLAS standard generators are 2B/3B; they are 2A/3B (ATLAS v3), which is also credited.
- Proposition 6 gives a table-only proof that t is in 2B and w in 3A.
- Remark that a support class of M can only be 29A (left open).
- Notes 332–334 (Ogg's primes, coefficients of j, why 196883) are reproductions of known results and are not in the paper.

## Checks
- Recomputed independently (review §2): structure constants, π = 1_{59:29}^M, σ = 143724/|M|, the bound 5622007631255133978225347923531983224831999999999, |2B| − 1, classes of t and w, the 29 product orders, the witnesses.
- Not checked: the classification of maximal subgroups (DLP 2025, DLPP 2024); the character table itself.

## Prior-work search
Read: arXiv 2607.28900, 2411.12230, 0710.3267 (v2), 0907.2028, 1507.01875 (v1), 1710.10434, 2006.01421, 2210.09635, 2505.05173; Breuer's CTblLib 1.3.11 manual ch. 11; ATLAS v3 page for M; Wilson 2001 (abstract and search). Classification: Theorem and Corollary 3 KNOWN (Breuer 2025); Corollary 4 (Fairbairn) NEW as far as searched; Corollary 5 NEW and small for the class pairs (2A,3C), (2B,3A), (2B,3C) and the correction of 3C in Craven's list (the nX-complementary generation literature was not read in full); Proposition 6 NEW and small.
