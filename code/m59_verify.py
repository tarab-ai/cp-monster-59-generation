# 336: independent verification of Theorem 1 and Corollary 2 of arXiv 2607.28900 (Dietrich, Lee, Pisani, Rizzoli),
# from the words of its Figure 1 as extracted from the arXiv HTML (lit/monster59/figure1_extracted.txt).
# Shares no code with the authors' tools/verify_generators.py. Run: .venv-mm/bin/python -I code/monster/m59_verify.py
import re, sys, time, json
from mmgroup import MM
t0 = time.time()
txt = open('lit/monster59/figure1_extracted.txt', encoding='utf8').read()
words = {}
for name in 'y', 'n', 't', 'w':
    m = re.search(name + r' = MM\(\s*((?:"[^"]*"\s*)+)\)', txt)
    if not m: sys.exit('word %s not found' % name)
    words[name] = ''.join(re.findall(r'"([^"]*)"', m.group(1)))
json.dump(words, open('data/monster/m59_words.json', 'w'), indent=1)
for k, v in words.items(): print("word %s: %d characters, %d atoms, starts %s" % (k, len(v), v.count('*') + 1, v[:28]))
# compare y, n with the authors' artifact file (downloaded separately)
art = json.load(open('lit/monster59/monster_59_29_generators.json'))
same = {k: art['generators'][k]['string'] == words[k] for k in ('y', 'n')}
print("y and n equal to the strings in the authors' artifact file:", same)
y, n, t, w = (MM(words[k]) for k in ('y', 'n', 't', 'w'))

# ---- Theorem 1: the presentation <y, n | y^59, n^29, y^n = y^3> holds; mmgroup's x**g is g^-1 x g
def order(g):
    t1 = time.time(); o = g.order(); return o, time.time() - t1
oy, ty_ = order(y); on, tn_ = order(n)
rel = (y ** n == y ** 3)
print("Theorem 1 relations: order(y) = %d (%.2f s), order(n) = %d (%.2f s), y**n == y**3: %s" % (oy, ty_, on, tn_, rel))
print("also: y**n == y**3 with explicit conjugation n**-1 * y * n == y**3:", (n ** -1 * y * n == y ** 3), "; y != 1:", y != MM(1), "; y**59 == 1:", y ** 59 == MM(1), "; n**29 == 1:", n ** 29 == MM(1))
print("arithmetic: order of 3 modulo 59 is", next(k for k in range(1, 60) if pow(3, k, 59) == 1), "(so the presented group is the semidirect product Z/59 : Z/29 of order 1711)")
T1 = (oy == 59 and on == 29 and rel)

# ---- Corollary 2, computational parts
ot, _ = order(t); ow, _ = order(w)
c1 = (ot == 2, n ** t == n ** -1, ow == 3, n * w == w * n, w ** t == w)
print("t involution: %s ; t inverts n: %s ; w of order 3: %s ; w centralises n: %s ; t centralises w: %s" % c1)
inverters = [t * n ** i for i in range(29)]
inv_ok = all(s.order() == 2 and n ** s == n ** -1 for s in inverters)
print("all 29 elements t*n**i are involutions inverting n:", inv_ok, "(%.1f s so far)" % (time.time() - t0))
six = [(t * n ** i * w ** j).order() for i in range(29) for j in (1, 2)]
print("orders of t*n**i*w**j for j = 1, 2: all 6:", all(o == 6 for o in six), "; distinct values:", sorted(set(six)))
orders = [(y * s).order() for s in inverters]
print("orders of y*s over the 29 involutions s = t*n**i inverting n:", orders)
print("3 among them:", 3 in orders, "; multiset:", {o: orders.count(o) for o in sorted(set(orders))})
C2 = all(c1) and inv_ok and all(o == 6 for o in six) and (3 not in orders)

# ---- the claim about PSL2(59): an involution s inverting the torus element n0 with |y0*s| = 3 exists, for every pair (y0, n0) of the given shape
p = 59
def mul(a, b): return [[(a[0][0]*b[0][0] + a[0][1]*b[1][0]) % p, (a[0][0]*b[0][1] + a[0][1]*b[1][1]) % p], [(a[1][0]*b[0][0] + a[1][1]*b[1][0]) % p, (a[1][0]*b[0][1] + a[1][1]*b[1][1]) % p]]
def is_pm_identity(a): return a in ([[1, 0], [0, 1]], [[p - 1, 0], [0, p - 1]])
def psl_order(a):
    b = a
    for k in range(1, 200):
        if is_pm_identity(b): return k
        b = mul(b, a)
    return None
def inv(a):
    d = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) % p; di = pow(d, p - 2, p)
    return [[a[1][1] * di % p, -a[0][1] * di % p], [-a[1][0] * di % p, a[0][0] * di % p]]
lam = next(x for x in range(1, p) if x * x % p == 3)
n0 = [[pow(lam, p - 2, p), 0], [0, lam]]   # n0^-1 y0 n0 = y0^(lam^2) = y0^3 for y0 unipotent upper triangular
results = []
for b in range(1, p):          # y0 = [[1, b], [0, 1]], every nontrivial element of the unipotent group
    y0 = [[1, b], [0, 1]]
    assert mul(mul(inv(n0), y0), n0) == [[1, 3 * b % p], [0, 1]], (b, mul(mul(inv(n0), y0), n0))       # y0^n0 = y0^3 in the convention x^g = g^-1 x g
    invs = []
    for a in range(1, p):      # candidates s = [[0, a], [-1/a, 0]]
        s = [[0, a], [(-pow(a, p - 2, p)) % p, 0]]
        if psl_order(s) == 2 and mul(mul(inv(s), n0), s) == inv(n0): invs.append(s)
    # count distinct involutions in PSL2 (s and -s are equal)
    distinct = {tuple(min(tuple(map(tuple, s)), tuple(map(tuple, [[(-x) % p for x in r] for r in s])))) for s in invs}
    ords = sorted(psl_order(mul(y0, s)) for s in invs)
    results.append((b, len(distinct), ords.count(3) // 2, sorted(set(ords))))
print("PSL2(59): lambda with lambda^2 = 3 is", lam, "; order of n0 in PSL2(59):", psl_order(n0))
print("PSL2(59): for each b (y0 = [[1,b],[0,1]]): number of involutions inverting n0, number of them with |y0*s| = 3, set of orders |y0*s|:")
print("  all b give %d inverting involutions: %s ; all b give exactly one s with |y0 s| = 3: %s ; orders seen: %s" % (results[0][1], all(r[1] == results[0][1] for r in results), all(r[2] == 1 for r in results), sorted(set(o for r in results for o in r[3]))))
# brute-force check that these are ALL involutions of PSL2(59) inverting n0 (any matrix, not only anti-diagonal)
cnt = 0
ninv = inv(n0)
for a in range(p):
    for b_ in range(p):
        for c in range(p):
            for d in range(p):
                if (a * d - b_ * c) % p != 1: continue
                s = [[a, b_], [c, d]]
                if mul(mul(inv(s), n0), s) == ninv and psl_order(s) == 2: cnt += 1
print("brute force over all of SL2(59): matrices s with det 1, s^-1 n0 s = n0^-1 and s of order 2 in PSL2: %d (= 2 x %d, counting s and -s)" % (cnt, cnt // 2))
L = (results[0][1] == 29 and all(r[2] == 1 for r in results) and cnt == 58)
print("time %.1f s" % (time.time() - t0))
print("T1 %s C2 %s L %s" % (T1, C2, L))
