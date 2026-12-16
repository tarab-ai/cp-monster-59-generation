# 336: M-classes of the elements in Figure 1 of arXiv 2607.28900 and of the products y*s, via mmgroup's chi_powers
# (which succeeds when the element powers up to a 2B involution or lies in G_x0; chi[o/2] is computed with high probability).
# Run: .venv-mm/bin/python -I code/monster/m59_classes.py
import json, time
from mmgroup import MM
t0 = time.time()
words = json.load(open('data/monster/m59_words.json'))
y, n, t, w = (MM(words[k]) for k in ('y', 'n', 't', 'w'))
def probe(name, g):
    t1 = time.time()
    try:
        o, chi, h = g.chi_powers()
    except Exception as e:
        print("%-12s chi_powers raised %r" % (name, e)); return None
    items = ", ".join("chi[%d]=%s" % (e, chi[e]) for e in sorted(chi)) if chi else str(chi)
    print("%-12s order %3d  %s  (%.1f s)" % (name, o, items, time.time() - t1))
    return o, chi
print("character of 196883 on involutions: 2A -> 4371, 2B -> 275; on order 3: 3A -> 782, 3B -> 53, 3C -> -1 (ATLAS, to be checked against the table file)")
probe("t", t)
probe("t*n (inv)", t * n)
probe("t*w", t * w)
probe("t*w**2", t * w ** 2)
probe("t*n*w", t * n * w)
probe("n", n); probe("w", w); probe("y", y); probe("n*w", n * w)
inverters = [t * n ** i for i in range(29)]
for i, s in enumerate(inverters):
    g = y * s
    probe("y*t*n^%d" % i, g)
print("time %.1f s" % (time.time() - t0))
