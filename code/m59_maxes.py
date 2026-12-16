# 336: which maximal subgroups of M have order divisible by 59?  Two independent sources: the online ATLAS v3 page for M
# (lit/monster59/atlas-v3-M.html, fetched 2026-12-16; the 2004-era list, still showing L2(59)) and the GAP ctbllib 1.3.11
# attribute files (data/monster/ctbllib/..., maxes list of M as of 01-May-2025, with the DLP corrections and 59:29).
# Run: python3 -I code/monster/m59_maxes.py
import re, html, json
M = 808017424794512875886459904961710757005754368000000000
s = open('lit/monster59/atlas-v3-M.html', encoding='utf8', errors='replace').read()
i = s.find('Maximal subgroups of M'); j = s.find('</TABLE>', i)
rows = re.findall(r'<TR[^>]*>(.*?)</TR>', s[i:j], flags=re.S | re.I)
atlas = []
for r in rows:
    cells = re.findall(r'<T[DH][^>]*>(.*?)(?=<T[DH]|</TR>|$)', r + '</TR>', flags=re.S | re.I)
    cells = [re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', '', c))).strip() for c in cells]
    if len(cells) >= 3 and re.fullmatch(r'[\d ]+', cells[1]):
        atlas.append((cells[0], int(cells[1].replace(' ', '')), int(cells[2].replace(' ', '')) if re.fullmatch(r'[\d ]+', cells[2]) else None))
print("ATLAS v3 page: %d maximal subgroups with orders" % len(atlas))
bad = [(n, o, ix) for n, o, ix in atlas if M % o != 0 or (ix is not None and ix != M // o)]
print("  rows whose order does not divide |M| or whose index disagrees:", bad)
div = [(n, o) for n, o, ix in atlas if o % 59 == 0]
print("  orders divisible by 59:", div)
print("  all names:", [n for n, o, ix in atlas])
D = 'data/monster/ctbllib/ctbllib-1.3.11/data/'
maxes = dict(json.load(open(D + 'attr_maxes.json'))['automatic'])['M']
sizes = dict(json.load(open(D + 'attr_size.json'))['automatic'])
print("ctbllib 1.3.11 (attribute files dated %s): %d maximal subgroups of M" % (json.load(open(D + 'attr_maxes.json'))['version'], len(maxes)))
missing = [m for m in maxes if m not in sizes]
print("  names without a stored size:", missing)
div2 = [(m, sizes[m]) for m in maxes if m in sizes and sizes[m] % 59 == 0]
print("  orders divisible by 59:", div2)
print("  all names:", maxes)
print("  sizes dividing |M|:", all(M % sizes[m] == 0 for m in maxes if m in sizes))
odd59 = [(m, sizes[m], sizes[m] % 2) for m, _ in div2]
print("  parity of those orders (1 = odd):", odd59)
print("RESULT: in both lists every maximal subgroup of order divisible by 59 is named; ATLAS-era: %s ; ctbllib 2025: %s" % ([n for n, o in div], [m for m, o in div2]))
v, m = 0, M
while m % 59 == 0: m //= 59; v += 1
print("59-adic valuation of |M|: %d (so a subgroup of order 59 is a Sylow 59-subgroup, and 59:29 is its normaliser)" % v)
print("orders in the 2025 list that are even: %d of %d; the only odd-order maximal subgroup(s): %s" % (sum(1 for mm in maxes if sizes[mm] % 2 == 0), len(maxes), [mm for mm in maxes if sizes[mm] % 2 == 1]))
