# Puts all runs together.  usage: from ana import *
# A run = one climb with its own random numbers. Averages are taken over probabilities, weighted with the number of throws M.
# A value is given only if ALL finished runs of that case reached it and at least MINROOTS different first throws stand behind it.
import re,glob,collections,math,os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
OLD=os.path.join(HERE,'old')
SH={2:.1,3:.0316,4:.01}; MINROOTS=100
R=collections.defaultdict(list); OFF=collections.defaultdict(list)
def load(pattern,src,into):
    for f in sorted(glob.glob(pattern)):
        t=open(f).read(); b=os.path.basename(f)
        if not re.search(r'^end',t,re.M): continue
        m0=re.search(r'_M(\d+)',b); M=int(m0[1]) if m0 else {'4':200000,'5':150000}[re.search(r'_n(\d)',b)[1]]
        r=dict(M=M,lp={},roots={},src=src,f=b); key=None
        for m in re.finditer(r'^n=(\d) d=(\d) share=(\S+) k=(\d+) log10P=(\S+) stage=\d+ roots=(\d+)',t,re.M):
            key=(int(m[1]),int(m[2]),float(m[3])); k=int(m[4]); r['lp'][k]=float(m[5]); r['roots'][k]=int(m[6])
        if key: into[key].append(r)
load(OLD+'/*.txt','old',R); load(HERE+'/new/*.txt','new',R); load(HERE+'/set/*.txt','set',R)
load(HERE+'/off/*.txt','off',OFF); load(HERE+'/off2/*.txt','off',OFF)
def runs(n,d,s=None,off=False): return (OFF if off else R)[(n,d,s or SH[d])]
def pool(rs,k):
    w=np.array([r['M'] for r in rs],float); x=np.array([r['lp'][k] for r in rs]); m=x.max(); return m+math.log10((w*10**(x-m)).sum()/w.sum())
def jack(rs,f):
    """standard error of f(runs), leaving out one run at a time, allowing for different sizes"""
    N=len(rs)
    if N<3: return None
    W=sum(r['M'] for r in rs); full=f(rs); v=0; ps=[]; hs=[]
    for i in range(N):
        h=W/rs[i]['M']; q=rs[:i]+rs[i+1:]; ps.append(h*full-(h-1)*f(q)); hs.append(h)
    mean=sum(p/h for p,h in zip(ps,hs)); return math.sqrt(sum((p-mean)**2/(h-1) for p,h in zip(ps,hs))/N)
def logp(n,d,k,s=None,off=False,minroots=None):
    rs=runs(n,d,s,off)
    if not rs or any(k not in r['lp'] for r in rs): return None
    ro=sum(r['roots'][k] for r in rs)
    if ro<(MINROOTS if minroots is None else minroots): return None
    return dict(v=pool(rs,k),se=jack(rs,lambda q:pool(q,k)),runs=len(rs),roots=ro,lo=min(r['lp'][k] for r in rs),hi=max(r['lp'][k] for r in rs),M=sum(r['M'] for r in rs))
def L(n): return n*(n-1)//2
def ks(n,d,s=None,**kw):
    out=[]
    for k in range(1,80):
        if logp(n,d,k,s,**kw): out.append(k)
        elif out: break
    return out
def cost(n,d,a,b,s=None,**kw):
    """mean cost per collision, in powers of ten, from collision a+1 to b"""
    if not logp(n,d,a,s,**kw) or not logp(n,d,b,s,**kw): return None
    rs=runs(n,d,s,kw.get('off',False)); f=lambda q:(pool(q,a)-pool(q,b))/(b-a)
    return dict(c=f(rs),se=jack(rs,f),each=[f([r]) for r in rs],runs=len(rs),roots=sum(r['roots'][b] for r in rs))
if __name__=='__main__':
    for T,nm in ((R,''),(OFF,'OFF ')):
      for (n,d,s) in sorted(T,key=lambda z:(z[1],-z[2],z[0])):
        o=T is OFF
        print(f'--- {nm}n={n} d={d} share={s} L={L(n)} runs={len(T[n,d,s])} throws={sum(r["M"] for r in T[n,d,s])}')
        print(' '.join(f"{k}:{q['v']:.2f}"+(f"±{q['se']:.2f}" if q['se'] is not None else '')+f"({q['roots']})" for k in ks(n,d,s,off=o) for q in [logp(n,d,k,s,off=o)]))
