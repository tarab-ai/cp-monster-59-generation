# Independent parse of ctbllib 1.3.11 MOT("M") (reviewer's code; shares nothing with code/monster/).
# usage: python3 -I mtab.py <ctomonst.tbl>
import sys, re, json, cmath
from fractions import Fraction
from mpmath import mp, mpc, mpf, exp, pi, nint
mp.dps = 90
s = open(sys.argv[1]).read()
i = s.index('MOT("M",\n'); j = s.index('ARC("M","CAS"', i)
blk = s[i:j]
# split top-level args of MOT(...)
body = blk[len('MOT('):blk.rindex(')')]
args=[]; depth=0; cur=''; instr=False
for ch in body:
    if ch=='"': instr = not instr
    if not instr:
        if ch in '[(': depth+=1
        elif ch in '])': depth-=1
        elif ch==',' and depth==0: args.append(cur); cur=''; continue
    cur+=ch
args.append(cur)
cent = [int(x) for x in re.sub(r'\s','',args[2]).strip('[]').split(',')]
N = len(cent); G = cent[0]
# power maps: sparse list
pm_txt = re.sub(r'\s','',args[3])[1:-1]
pms={}; depth=0; cur=''; idx=1
for ch in pm_txt:
    if ch=='[': depth+=1
    if ch==']': depth-=1
    if ch==',' and depth==0:
        if cur: pms[idx]=[int(x) for x in cur.strip('[]').split(',')]
        idx+=1; cur=''; continue
    cur+=ch
if cur: pms[idx]=[int(x) for x in cur.strip('[]').split(',')]
primes=sorted(pms)
# irreducibles: entries are integer-coefficient sums of E(n)^k ; represent as list of (coef, Fraction(k,n))
irr_txt = re.sub(r'\s','',args[4])[1:-1]
items=[]; depth=0; cur=''
for ch in irr_txt:
    if ch=='[': depth+=1
    if ch==']': depth-=1
    if ch==',' and depth==0: items.append(cur); cur=''; continue
    cur+=ch
items.append(cur)
def parse_entry(e):
    # tokens: [+-] [int*] E(n)[^k] | int
    terms=[]
    for m in re.finditer(r'([+-]?)(\d+)?(\*)?(E\((\d+)\)(\^(\d+))?)?', e):
        if m.group(0)=='' : continue
        sg = -1 if m.group(1)=='-' else 1
        c = int(m.group(2)) if m.group(2) else 1
        if m.group(4):
            n=int(m.group(5)); k=int(m.group(7) or 1)
            terms.append((sg*c, Fraction(k,n)))
        else:
            assert m.group(2), e
            terms.append((sg*c, Fraction(0)))
    return terms
chars=[]
k_=0
while k_ < len(items):
    it=items[k_]
    if it=='[GALOIS':
        pass
    if it.startswith('[GALOIS'):
        a,b = re.match(r'\[GALOIS,\[(\d+),(\d+)\]\]', it).groups()
        base = chars[int(a)-1]
        chars.append([[(c, (f*int(b))%1) for c,f in ent] for ent in base])
    else:
        ents = it.strip('[]').split(',')
        assert len(ents)==N, (len(ents), it[:50])
        chars.append([parse_entry(x) for x in ents])
    k_+=1
nGal = sum(1 for it in items if it.startswith('[GALOIS'))
def val(ent): return sum((mpc(c)*exp(2j*pi*f) if f else mpc(c)) for c,f in ent) if ent else mpc(0)
X = [[val(e) for e in ch] for ch in chars]
print("classes", N, "characters", len(X), "of which GALOIS", nGal)
# orders via power maps
def power(cl, n):
    for p in primes:
        while n % p == 0:
            cl = pms[p][cl-1]; n//=p
    assert n==1
    return cl
def smooth(n):
    for p in primes:
        while n%p==0: n//=p
    return n==1
order=[None]*(N+1)
for c in range(1,N+1):
    n=1
    while not (smooth(n) and power(c,n)==1): n+=1
    order[c]=n
# names: within an order, decreasing centraliser, ties by position
names={}
from collections import defaultdict
byo=defaultdict(list)
for c in range(1,N+1): byo[order[c]].append(c)
for o,cl in byo.items():
    cl=sorted(cl, key=lambda c:(-cent[c-1], c))
    for t,c in enumerate(cl):
        L=''; t2=t
        L = chr(65+t2) if t2<26 else chr(65+t2//26-1)+chr(65+t2%26)
        names[c]=f"{o}{L}"
idx={v:k for k,v in names.items()}
# checks
dev=0
for a in range(len(X)):
    for b in (a, (a+1)%len(X)):
        ip=sum(X[a][c]*X[b][c].conjugate()/cent[c] for c in range(N))
        dev=max(dev, abs(ip-(1 if a==b else 0)))
print("orthogonality dev (norms + neighbour inner products):", mp.nstr(dev,3))
print("sum chi(1)^2 == |M|:", nint(sum(abs(x[0])**2 for x in X).real)==G)
print("chi2(1) =", mp.nstr(X[1][0].real,12) if len(X)>1 else None)
def xi(a,b,c):
    A,B,C=idx[a]-1,idx[b]-1,idx[c]-1
    sz=lambda k: mpf(G)/cent[k]
    S=sum(x[A]*x[B]*x[C].conjugate()/x[0] for x in X)
    v=sz(A)*sz(B)/G*S
    r=nint(v.real)
    assert abs(v-r)<mpf(10)**-40, (a,b,c,v)
    return int(r)
out={}
out['cent']={n:cent[idx[n]-1] for n in ['1A','2A','2B','3A','3B','3C','4A','29A','59A','59B','87A']}
out['chi196883']={n:int(nint(X[1][idx[n]-1].real)) for n in ['2A','2B','3A','3B','3C','6C','29A']}
out['pm59A']={'^2':names[pms[2][idx['59A']-1]], '^3':names[pms[3][idx['59A']-1]]}
out['87A^29']=names[power(idx['87A'],29)]
for X2 in ['2A','2B']:
    z=[names[c] for c in range(1,N+1) if xi(X2,names[c],'59A')==0]
    out[f'zero_{X2}_K_59A']=z
    out[f'nonzero_count_{X2}']=N-len(z)
for t in [('2A','3A','59A'),('2A','3B','59A'),('2A','3C','59A'),('2A','4A','59A'),('2B','3A','59A'),('2B','3B','59A'),('2B','3C','59A'),('2B','4A','59A'),('2A','2A','29A'),('2A','2B','29A'),('2B','2B','29A'),('2B','59A','59A'),('2A','59A','59A')]:
    out['xi'+str(t)]=xi(*t)
# permutation character 1_{59:29}^M : values on 29A, 59A, 59B
H=1711; ord29_in_H=59*28
out['pi(29A)']=Fraction(cent[idx['29A']-1]*ord29_in_H, H)
out['pi(59A)']=Fraction(cent[idx['59A']-1]*29, H)
# decompose pi: <pi,chi> = (1/|M|) sum |cls| pi chi-bar
pi1=Fraction(G,H)
mults=[]
for x in X:
    v = mpf(int(pi1))*x[0] + (mpf(G)/cent[idx['29A']-1])*84*x[idx['29A']-1].conjugate() + (mpf(G)/59)*(x[idx['59A']-1]+x[idx['59B']-1]).conjugate()
    v=v/G; r=nint(v.real); assert abs(v-r)<1e-30; mults.append(int(r))
out['pi_mults_min']=min(mults); out['pi_trivial']=mults[0]
out['pi_deg_ok']= sum(m*int(nint(x[0].real)) for m,x in zip(mults,X))==pi1
out['sigma_num']=84*H; out['u_bound']=G//(84*H)-1; out['divisible']=G%(84*H)==0
out['|2B|-1']=G//cent[idx['2B']-1]-1
for k,v in out.items(): print(k, v)
