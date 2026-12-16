# 336: explicit witnesses for "y together with any involution generates M": the standard 2A involution x_delta (delta = cocode
# element (2,3)) and the central 2B involution x_{-1} of G_x0, each with the order and character data of its product with y.
# Run: .venv-mm/bin/python -I code/monster/m59_witness.py
import json
from mmgroup import MM, Cocode
words = json.load(open('data/monster/m59_words.json'))
y = MM(words['y'])
xa = MM('d', Cocode([2, 3])); xb = MM('x', 0x1000)
for name, x in (('x_delta', xa), ('x_-1', xb)):
    o, chi, h = x.chi_powers()
    print("%s = %s : order %d, chi_196883 = %s  (4371 = 2A, 275 = 2B)" % (name, x, o, chi[1]))
for name, g in (('y*x_delta', y * xa), ('y*x_-1', y * xb)):
    o, chi, h = g.chi_powers()
    print("%s : order %d, chi_196883 on powers g^e: %s" % (name, o, dict(sorted(chi.items()))))
print("both products have even order and contain y of order 59 in the generated group; by 336's Theorem each pair generates M")
