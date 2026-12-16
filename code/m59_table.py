# 336: the Monster's character table (GAP ctbllib 1.3.11, data/ctomonst.tbl, downloaded 2026-12-16) parsed in pure Python;
# element orders and ATLAS class names from the power maps; orthogonality checks; class multiplication coefficients
# xi(2X, K, 59A) for X = A, B and all 194 classes K (Craven 2015's computation, redone without GAP), xi(2X, 2Y, 29A),
# centraliser orders and power maps used in 336.  Run: .venv/bin/python -I code/monster/m59_table.py
import re, sys, json, time
from fractions import Fraction
from math import gcd
t0 = time.time()
D = 'data/monster/ctbllib/ctbllib-1.3.11/data/'
s = open(D + 'ctomonst.tbl', encoding='utf8').read()
i = s.find('MOT("M",'); j = s.find(');', i); body = s[i + 8:j]
comps, depth, start = [], 0, None
for k, ch in enumerate(body):
    if ch == '[':
        if depth == 0: start = k
        depth += 1
    elif ch == ']':
        depth -= 1
        if depth == 0: comps.append(body[start:k + 1])
assert len(comps) == 5, len(comps)
def gap_list(txt):
    """GAP list literal with possible holes ([,x,,y]) -> Python (None for holes); only digits, brackets, commas, minus, E(), ^, +, GALOIS allowed."""
    txt = re.sub(r'\s+', '', txt)
    assert re.fullmatch(r'[-0-9\[\],()E^+GALOIS]*', txt), 'unexpected characters in table data'
    txt = re.sub(r'\[,', '[None,', txt)
    while ',,' in txt: txt = txt.replace(',,', ',None,')
    txt = txt.replace(',]', ',None]')
    return txt
centralisers = eval(gap_list(comps[1]), {'__builtins__': {}}, {'None': None})
ncl = len(centralisers); assert ncl == 194
ORDER_M = centralisers[0]
pm_txt = gap_list(comps[2]); powermaps = eval(pm_txt, {'__builtins__': {}}, {'None': None})
primes = [p + 1 for p in range(len(powermaps)) if powermaps[p] is not None]   # GAP position p holds the p-th power map
print("classes:", ncl, " |M| =", ORDER_M, " power maps for primes", primes)
for p in primes: assert len(powermaps[p - 1]) == ncl

# ---- cyclotomic values: dict {(n, e): Fraction} meaning sum coeff * E(n)^e ; rationals as {(1, 0): c}
def cyc_from_expr(expr):
    """parse a GAP expression: signed terms, each an integer, E(n), E(n)^e or k*E(n)^e"""
    val = {}
    for m in re.finditer(r'([+-]?)([^+-]+)', expr.replace(' ', '')):
        sign = -1 if m.group(1) == '-' else 1
        term = m.group(2)
        mm = re.fullmatch(r'(?:(\d+)\*)?E\((\d+)\)(?:\^(\d+))?', term)
        if mm:
            coef = int(mm.group(1)) if mm.group(1) else 1; n = int(mm.group(2)); e = int(mm.group(3)) if mm.group(3) else 1
            key = (n, e % n)
        else:
            assert re.fullmatch(r'\d+', term), term
            coef = int(term); key = (1, 0)
        val[key] = val.get(key, 0) + sign * coef
    return {k: Fraction(v) for k, v in val.items() if v != 0}
def parse_value(tok):
    tok = tok.strip()
    if re.fullmatch(r'-?\d+', tok): return {(1, 0): Fraction(int(tok))} if int(tok) != 0 else {}
    return cyc_from_expr(tok)
def split_top(txt):
    """split the inside of a bracket at top-level commas"""
    out, depth, cur = [], 0, []
    for ch in txt:
        if ch == '[' or ch == '(': depth += 1
        if ch == ']' or ch == ')': depth -= 1
        if ch == ',' and depth == 0: out.append(''.join(cur)); cur = []
        else: cur.append(ch)
    out.append(''.join(cur)); return out
irr_txt = re.sub(r'\s+', '', comps[3])[1:-1]
rows = split_top(irr_txt)
assert len(rows) == 194, len(rows)
def galois(val, m):
    out = {}
    for (n, e), c in val.items():
        key = (n, (e * m) % n); out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}
chars = [None] * 194
pending = []
for r, row in enumerate(rows):
    g = re.fullmatch(r'\[GALOIS,\[(\d+),(\d+)\]\]', row)
    if g: pending.append((r, int(g.group(1)) - 1, int(g.group(2)))); continue
    vals = split_top(row[1:-1]); assert len(vals) == 194, (r, len(vals))
    chars[r] = [parse_value(v) for v in vals]
for r, src, m in pending:
    assert chars[src] is not None
    chars[r] = [galois(v, m) for v in chars[src]]
print("characters parsed: %d direct, %d by GALOIS" % (194 - len(pending), len(pending)))

# ---- numeric evaluation (for orthogonality checks and as a cross-check of the exact rational extraction)
import mpmath as mp
mp.mp.dps = 50
_E = {}
def E(n, e):
    k = (n, e % n)
    if k not in _E: _E[k] = mp.expjpi(mp.mpf(2 * (e % n)) / n)
    return _E[k]
def num(val): return sum(mp.mpf(c.numerator) / c.denominator * E(n, e) for (n, e), c in val.items()) if val else mp.mpc(0)
X = [[num(v) for v in row] for row in chars]
deg = [X[r][0].real for r in range(194)]
assert all(abs(deg[r] - mp.nint(deg[r])) < mp.mpf("1e-30") for r in range(194))   # round() would go through a float and lose digits above 2^53
degs = [int(mp.nint(deg[r])) for r in range(194)]
assert sum(d * d for d in degs) == ORDER_M, "sum of squares of degrees"
# row orthonormality: sum_i chi(g_i) conj(psi(g_i)) / |C(g_i)| = delta
worst = mp.mpf(0)
for r in range(194):
    for q in (r, (r + 1) % 194, (r * 7 + 3) % 194):
        val = sum(X[r][i] * mp.conj(X[q][i]) / centralisers[i] for i in range(194))
        worst = max(worst, abs(val - (1 if q == r else 0)))
print("orthogonality: largest deviation over 194 norms and 388 inner products: %.1e" % worst)
assert worst < mp.mpf('1e-35')
# column orthogonality for a few columns
for (a, b) in ((0, 0), (1, 1), (2, 2), (151, 151), (151, 152), (96, 96), (3, 4)):
    val = sum(X[r][a] * mp.conj(X[r][b]) for r in range(194))
    want = centralisers[a] if a == b else 0
    assert abs(val - want) < mp.mpf('1e-30') * max(1, centralisers[a]), (a, b, val)
print("column orthogonality holds for the checked columns")

# ---- element orders from the power maps, ATLAS class names
def power_class(i, n):
    c = i
    for p in primes:
        while n % p == 0:
            c = powermaps[p - 1][c] - 1; n //= p
    assert n == 1, "n has a prime factor outside the table's primes"
    return c
orders = []
for i in range(194):
    for n in range(1, 400):
        try:
            if power_class(i, n) == 0: orders.append(n); break
        except AssertionError:
            continue
    else: sys.exit("no order for class %d" % i)
names = []
seen = {}
for i in range(194):
    o = orders[i]; k = seen.get(o, 0); seen[o] = k + 1
    names.append("%d%s" % (o, chr(ord('A') + k)))
idx = {nm: i for i, nm in enumerate(names)}
print("element orders present:", sorted(set(orders)))
print("largest element order:", max(orders), " classes of order 2:", [names[i] for i in range(194) if orders[i] == 2])
for nm in ('1A', '2A', '2B', '3A', '3B', '3C', '4A', '29A', '59A', '59B', '87A', '87B', '6A', '6B', '6C', '6D', '6E', '6F', '119A', '119B'):
    i = idx[nm]; print("  class %-4s index %3d  |C| = %-40d chi_196883 = %s" % (nm, i + 1, centralisers[i], chars[1][i] if (1, 0) in chars[1][i] or not chars[1][i] else 'irrational'))
print("sanity: 59A is class", idx['59A'] + 1, "(Craven used column 152; ctbllib fusion of 59:29 maps its order-59 classes to 152, 153); 29A is class", idx['29A'] + 1)
# character 196883 values (second character) on rational classes used in 336
chi2 = lambda nm: chars[1][idx[nm]].get((1, 0), None)
print("chi_196883 on 2A, 2B, 3A, 3B, 3C: ", [str(chi2(nm)) for nm in ('2A', '2B', '3A', '3B', '3C')])
print("classes of order 6 with chi_196883 = 14:", [names[i] for i in range(194) if orders[i] == 6 and chars[1][i].get((1, 0)) == 14])
print("29th power of 87A, 87B:", names[power_class(idx['87A'], 29)], names[power_class(idx['87B'], 29)], "; 3rd power:", names[power_class(idx['87A'], 3)])
print("2nd power map on 59A:", names[power_class(idx['59A'], 2)], "; 3rd:", names[power_class(idx['59A'], 3)], "; 4th:", names[power_class(idx['59A'], 4)])

# ---- exact cyclotomic arithmetic for class multiplication coefficients
def cmul(u, v):
    out = {}
    for (n1, e1), c1 in u.items():
        for (n2, e2), c2 in v.items():
            L = n1 * n2 // gcd(n1, n2); key = (L, (e1 * (L // n1) + e2 * (L // n2)) % L)
            out[key] = out.get(key, 0) + c1 * c2
    return out
def cconj(u): return {(n, (-e) % n): c for (n, e), c in u.items()}
def cadd(u, v, scale=1):
    out = dict(u)
    for k, c in v.items(): out[k] = out.get(k, 0) + c * scale
    return out
def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            r -= r // p
            while m % p == 0: m //= p
        p += 1
    if m > 1: r -= r // m
    return r
def mobius(n):
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    if m > 1: r = -r
    return r
def ramanujan(L, e):   # sum over units u mod L of E(L)^(u e)
    g = gcd(e, L); d = L // g
    return Fraction(mobius(d) * phi(L), phi(d))
def rational_part(u):
    """(1/phi(L)) * trace of u, exact; equals u when u is rational"""
    tot = Fraction(0)
    for (n, e), c in u.items():
        tot += c * ramanujan(n, e) / phi(n)
    return tot
def structure_constant(a, b, c):
    """number of pairs (x, y) in class a x class b with x y = fixed z in class c (GAP's ClassMultiplicationCoefficient)"""
    S = {}
    for r in range(194):
        term = cmul(cmul(chars[r][a], chars[r][b]), cconj(chars[r][c]))
        S = cadd(S, term, Fraction(1, degs[r]))
    S_rat = rational_part(S)
    # numeric cross-check that S is rational and equals S_rat
    S_num = sum(X[r][a] * X[r][b] * mp.conj(X[r][c]) / degs[r] for r in range(194))
    assert abs(S_num - mp.mpf(S_rat.numerator) / S_rat.denominator) < mp.mpf('1e-30'), (names[a], names[b], names[c], S_num, S_rat)
    xi = Fraction(ORDER_M) * S_rat / (centralisers[a] * centralisers[b])
    assert xi.denominator == 1 and xi >= 0, (names[a], names[b], names[c], xi)
    return int(xi)
c59 = idx['59A']; c29 = idx['29A']
print("xi(2A,2A,29A) = %d, xi(2A,2B,29A) = %d, xi(2B,2B,29A) = %d" % (structure_constant(idx['2A'], idx['2A'], c29), structure_constant(idx['2A'], idx['2B'], c29), structure_constant(idx['2B'], idx['2B'], c29)))
zero = {'2A': [], '2B': []}
nz = {'2A': 0, '2B': 0}
table = {}
for inv in ('2A', '2B'):
    for b in range(194):
        xi = structure_constant(idx[inv], b, c59)
        table[(inv, names[b])] = xi
        if xi == 0: zero[inv].append(names[b])
        else: nz[inv] += 1
    print("xi(%s, K, 59A) = 0 exactly for K in %s ; nonzero for the other %d classes" % (inv, zero[inv], nz[inv]))
json.dump({'%s,%s' % k: v for k, v in table.items()}, open('data/monster/xi_2X_K_59A.json', 'w'), indent=0)
print("smallest nonzero xi(2A,K,59A): %s ; smallest nonzero xi(2B,K,59A): %s" % (min((v, k) for k, v in table.items() if k[0] == '2A' and v), min((v, k) for k, v in table.items() if k[0] == '2B' and v)))
print("xi(2A,59A,59A) = %d, xi(2B,59A,59A) = %d, xi(2B,59B,59A) = %d" % (table[('2A', '59A')], table[('2B', '59A')], table[('2B', '59B')]))
print("time %.1f s" % (time.time() - t0))

# ---- consistency of the structure-constant arithmetic by a second identity: with T(a,b,c) = #{(x,y) in a x b : xy in c}
# = xi(a,b,c) * |c|, one has T(a,b,c) = T(a', c, b) (from y = x^-1 z) and T(a,b,c) = T(b,a,c); inverse classes from the power maps.
def inverse_class(i): return power_class(i, orders[i] - 1) if orders[i] > 1 else i
def T(a, b, c): return structure_constant(a, b, c) * (ORDER_M // centralisers[c])
checks = []
for inv in ('2A', '2B'):
    for K in ('3A', '3B', '3C', '4A', '5A', '5B', '6C', '29A', '59A', '59B', '87A', '119A'):
        a, b, c = idx[inv], idx[K], c59
        t1, t2, t3 = T(a, b, c), T(inverse_class(a), c, b), T(b, a, c)
        checks.append(t1 == t2 == t3)
        if K in ('3A', '3B', '3C', '4A'): print("  xi(%s,%s,59A) = %d ; T-identities agree: %s" % (inv, K, structure_constant(a, b, c), t1 == t2 == t3))
print("T-identity checks passed for all %d cases: %s" % (len(checks), all(checks)))
print("inverse class of 59A:", names[inverse_class(c59)], "; of 29A:", names[inverse_class(c29)])
print("|C(3A)| = %d divisible by 29: %s ; |C(3B)| divisible by 29: %s ; |C(3C)| divisible by 29: %s" % (centralisers[idx['3A']], centralisers[idx['3A']] % 29 == 0, centralisers[idx['3B']] % 29 == 0, centralisers[idx['3C']] % 29 == 0))
print("maximal subgroup orders: |59:29| = 1711 = 29*59: %s ; 1711 odd: %s" % (1711 == 29 * 59, 1711 % 2 == 1))
print("time %.1f s" % (time.time() - t0))

# ---- export for m59_spread.py: class data and the exact values needed for the permutation character of 59:29
export = {'order': ORDER_M, 'names': names, 'centralisers': centralisers, 'orders': orders, 'degrees': degs,
          'chi_29A': [str(chars[r][c29].get((1, 0), 0)) for r in range(194)],
          'chi_59A_plus_59B': [str(rational_part(cadd(chars[r][idx['59A']], chars[r][idx['59B']]))) for r in range(194)],
          'chi_2A': [str(chars[r][idx['2A']].get((1, 0), 0)) for r in range(194)], 'chi_2B': [str(chars[r][idx['2B']].get((1, 0), 0)) for r in range(194)]}
json.dump(export, open('data/monster/M-table-export.json', 'w'))
print("exported class data and the columns 1A, 2A, 2B, 29A, 59A+59B to data/monster/M-table-export.json")
