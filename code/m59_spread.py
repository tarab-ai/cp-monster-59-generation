# 336: consequences of "the only maximal overgroup of an element s of order 59 is N(<s>) = 59:29" for the generation
# literature: the permutation character of M on the cosets of 59:29 (forced by the fusion), the Breuer-Guralnick-Kantor
# quantity sigma(M, s) recomputed (they used M(M, s) = {L2(59)} after Holmes-Wilson 2004), the resulting lower bound for the
# uniform spread, and Fairbairn's 2009 upper bound |2B| - 1 which it exceeds.  Run: python3 -I code/monster/m59_spread.py
import json
from fractions import Fraction
T = json.load(open('data/monster/M-table-export.json'))
M = T['order']; names = T['names']; C = T['centralisers']; degs = T['degrees']
chi29 = [Fraction(x) for x in T['chi_29A']]; chi59 = [Fraction(x) for x in T['chi_59A_plus_59B']]
idx = {n: i for i, n in enumerate(names)}
H = 1711
assert C[idx['29A']] == 87 and C[idx['59A']] == 59 and C[idx['59B']] == 59
# permutation character pi = 1_H^M: pi(g) = |C_M(g)| * |g^M cap H| / |H|; H has 1652 elements of order 29 (one class 29A) and 58 of order 59 (29 in 59A, 29 in 59B)
pi1 = Fraction(M, H); pi29 = Fraction(87 * 1652, H); pi59 = Fraction(59 * 29, H)
assert pi1.denominator == 1 and pi29 == 84 and pi59 == 1
print("permutation character of M on M/(59:29): degree |M|/1711 = %d, value 84 on 29A, value 1 on 59A and 59B, 0 elsewhere" % pi1)
mult = [Fraction(degs[r], H) + pi29 * chi29[r] / 87 + chi59[r] / 59 for r in range(194)]
assert all(m.denominator == 1 and m >= 0 for m in mult), "multiplicities must be non-negative integers"
assert mult[0] == 1 and sum(mult[r] * degs[r] for r in range(194)) == pi1
print("decomposition into irreducibles: %d distinct constituents, all multiplicities non-negative integers, trivial character once, degrees sum to |M|/1711: True" % sum(1 for m in mult if m > 0))
print("largest multiplicity %d (character of degree %d); number of irreducibles missing from pi: %d" % (max(mult), degs[mult.index(max(mult))], sum(1 for m in mult if m == 0)))
# BGK: P(x, s) = Prob_g(<x, s^g> != M) = fpr(x, M/N(<s>)) = pi(x)/pi(1) since N(<s>) is the unique maximal overgroup of s
sigma = pi29 / pi1
print("sigma(M, 59A) = max_{x != 1} pi(x)/pi(1) = 84*1711/|M| = %d/|M| = 1/%d" % (sigma.numerator * M // sigma.denominator if False else 84 * 1711, M // (84 * 1711)))
assert M % (84 * 1711) == 0
k = M // (84 * 1711) - 1
print("uniform spread u(M) >= |M|/143724 - 1 = %d  (about %.3e)" % (k, k))
bgk = 3385007637938037777290625
print("Breuer-Guralnick-Kantor 2008 (with M(M,s) = {L2(59)}): sigma = 1/%d, i.e. u(M) >= %d (about %.3e)" % (bgk, bgk - 1, bgk - 1))
two_b = M // C[idx['2B']] - 1
print("Fairbairn 2009, 'Lemma 5: 2B is a support class': s(M) <= |2B| - 1 = %d (about %.3e)" % (two_b, two_b))
print("corrected lower bound exceeds Fairbairn's upper bound: %s ; ratio %.3e" % (k > two_b, k / two_b))
print("generating graph: an element of order 59 is adjacent to every element outside its normaliser: degree |M| - 1711 = %d" % (M - 1711))
print("classes x with P(x, s) > 0: 29A (84*1711/|M|), 59A and 59B (1711/|M|); every other nontrivial x generates M with EVERY element of order 59")
