# Reviewer's independent mmgroup check (shares no code with code/monster/). usage: python -I mmcheck.py <generators.json> <figure1_extracted.txt>
import sys, json, re, time
from mmgroup import MM
g=json.load(open(sys.argv[1]))['generators']
def find(d,k):
    if isinstance(d,dict):
        for kk,v in d.items():
            if kk==k and isinstance(v,str) and v.startswith('M<'): return v
            if kk==k and isinstance(v,dict):
                for vv in v.values():
                    if isinstance(vv,str) and vv.startswith('M<'): return vv
            r=find(v,k)
            if r: return r
    if isinstance(d,list):
        for v in d:
            r=find(v,k)
            if r: return r
y=MM(find(g,'y')); n=MM(find(g,'n'))
txt=open(sys.argv[2]).read()
def word(name):
    m=re.search(name+r'\s*=\s*MM\(\s*((?:"[^"]*"\s*)+)\)', txt)
    return MM(''.join(re.findall(r'"([^"]*)"', m.group(1))))
t=word('t'); w=word('w')
T=time.time()
print('order y,n,t,w:', y.order(), n.order(), t.order(), w.order())
print('n^-1 y n == y^3:', n**-1*y*n == y**3)
print('t inverts n:', t*n*t == n**-1, ' w commutes with n,t:', w*n==n*w, w*t==t*w)
I,_=t.conjugate_involution(); print('class of t via conjugate_involution (1=2A,2=2B):', I)
xd=MM('d',[2,3]); I2,_=xd.conjugate_involution(); print('x_delta(2,3) class:',I2, ' order y*x_delta:', (y*xd).order())
xm=MM('x',0x1000); I3,_=xm.conjugate_involution(); print('x_-1 class:',I3,' order y*x_-1:', (y*xm).order())
print('orders y*t*n^i:', [(y*t*n**i).order() for i in range(29)])
print('orders (n*w):', (n*w).order(), ' (nw)^29==w^2:', (n*w)**29==w**2)
print('t*w order', (t*w).order(), 'class of (t*w)^3:', ((t*w)**3).conjugate_involution()[0])
print('time', round(time.time()-T,1))
