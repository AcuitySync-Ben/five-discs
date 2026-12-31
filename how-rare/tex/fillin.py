# puts the long text blocks and the numbers into note.tex -> rare-chains.tex. Numbers in the text are written as <<python>> and computed from the raw runs.
import sys,re,json,math; sys.path.insert(0,'../run')
from ana import *
S=json.load(open('../run/shapes.json')); X2=json.load(open('../run/second.json')); D=json.load(open('direct.json'))
def nice(v):
    if v>=100: v=float(f'{v:.2g}')
    return f'{v:,.0f}'.replace(',','{,}')
def x(n,d,a,b,s=None): return nice(10**cost(n,d,a,b,s)['c'])            # times rarer per collision, mean from a to b
def x5(n,d,a,b): return f"{5*round(10**cost(n,d,a,b)['c']/5):.0f}"            # the same, to the nearest 5
def c(n,d,a,b,s=None): return f"{cost(n,d,a,b,s)['c']:.2f}"
def p(n,d,k,s=None): return f"{-logp(n,d,k,s)['v']:.1f}"
def odds(n,d,k): return nice(10**-logp(n,d,k)['v'])
def pc(n,d,j,w='path'): return f"{100*S[f'{n},{d},{j}'][w]:.0f}\\%"
def sh(n,d,j,w,f='.1f'): return format(S[f'{n},{d},{j}'][w],f)
def peak(n):
    K=[k for k in ks(n,2) if 2<=k<=L(n)+3]; return max(K,key=lambda k:cost(n,2,k-1,k)['c'])
def vv(n,d,k,off=False): return f"{-logp(n,d,k,off=off)['v']:.2f}"
def w2(n,d,k): return f"{-X2[f'{n},{d},{k}']['second']:.2f}"
def rise(n,d,k): return f"{cost(n,d,k-1,k)['c']-cost(n,d,k-2,k-1)['c']:.2f}"
def c1(n,d,a,b): return f"{cost(n,d,a,b,minroots=1)['c']:.2f}"      # values below the limit, always named as thin in the text
def ro(n,d,k): return logp(n,d,k,minroots=1)['roots']
def drop(k): return f"{logp(4,2,k,.4)['v']-logp(4,2,k,.00625)['v']:.1f}"
def dimadd(f): return f"{f(cost(n,d+1,L(n),L(n)+3)['c']-cost(n,d,L(n),L(n)+3)['c'] for n in (4,5,6) for d in (2,3)):.2f}"
def fac(n,d,k):
    z=10**(cost(n,d,k-1,k)['c']-cost(n,d,k-2,k-1)['c']); return f'{z:.1f}' if z<10 else f'{z:.0f}'
def direct_gap(): return f"{math.ceil(100*max(abs(z['direct']-z['smc']) for z in D.values() if z['count']>1000))/100:.2f}"
def many():
    a=[r['src']=='set' or r['f'].endswith('r25.txt') and 'd4' in r['f'] for q in R.values() for r in q]; print('runs with climb.cpp',sum(a),'of',len(a)); return 'Most' if sum(a)<.4*len(a) else 'Many' if sum(a)<.8*len(a) else 'Some'
def balladd(f): return f"{f(cost(n,d,L(n),L(n)+3)['c']-cost(n+1,d,L(n+1),L(n+1)+3)['c'] for n in (4,5) for d in (2,3,4)):.2f}"
def agree():
    m=0
    for n,d in ((4,2),(5,2),(6,2),(5,3)):
        for k in range(L(n),L(n)+7):
            a=logp(n,d,k,minroots=3000); o=logp(n,d,k,off=True,minroots=3000); q=X2.get(f'{n},{d},{k}'); q=q if q and q['fam']>=3000 else None
            z=([-a['v']] if a else [])+([-o['v']] if o else [])+([-q['second']] if q else [])
            if len(z)>1: m=max(m,max(z)-min(z))
    return f'{math.ceil(m*100)/100:.2f}'
def word(k): return ['none','one','two','three','four','five','six','seven','eight','nine','ten','eleven','twelve','thirteen','fourteen'][k]
def nineruns():
    v=[(r['lp'][36]-r['lp'][46])/10 for r in runs(9,2) if 46 in r['lp']]; print('nine runs',v); assert abs(v[0]-.894)<.001; return ' and '.join(f'{z:.2f}' for z in v[1:])
def offruns(n):
    k=logp(n,2,L(n),off=True)['runs']; return f"{word(k)} run{'s' if k>1 else ''}"
def offgap(n): return f"{100*(1-10**(logp(n,2,L(n),off=True)['v']-logp(n,2,L(n))['v'])):.0f}\\%"
def none(q): return 'none' if q['path']==0 else word(round(q['path']*q['N']))
_m=re.search(r'k=26 log10P=\S+ stage=\d+ roots=(\d+) kept=\d+ spread=(\S+)',open('../run/set/d2_n7_s0.1_M100000_m10_r41.txt').read()); FAM=(_m[1],word(round(1/float(_m[2])**2)))
CASES=[(n,d) for d in (2,3,4) for n in range(3,10) if runs(n,d) and logp(n,d,L(n))]
deep=max((-logp(n,d,ks(n,d)[-1])['v'],n,d,ks(n,d)[-1]) for n,d in CASES)
nruns=sum(len(runs(n,d,s)) for n,d,s in list(R)); 
E={}
import glob
_q=[re.search(r'throws (\d+), quad count = saved count (\d+), same order in double and quad (\d+)',open(z).read()) for z in glob.glob('../run/quad/*.txt')]; _q=[tuple(map(int,m.groups())) for m in _q if m]
QT=[sum(z) for z in zip(*_q)]; print('quad',QT); QUAD=f'{QT[0]:,}'.replace(',','{,}'); assert QT[0]==QT[1]==QT[2]
for q in re.split(r'^@@',open('text.txt').read(),flags=re.M)[1:]:
    k,v=q.split('\n',1); E[k.strip()]=v.strip()
t=open('note.tex').read()
for k in sorted(E,key=len,reverse=True): t=t.replace(k,E[k])
def ev(m):
    try: return str(eval(m[1]))
    except Exception as e: print('MISSING',m[1],repr(e)); return '\\textbf{??}'
t=re.sub(r'<<(.+?)>>',ev,t,flags=re.S)
t=re.sub(r'\\input\{(\w+)\}',lambda m:open(m[1]+'.tex').read().rstrip(),t)
open('rare-chains.tex','w').write(t)
print(re.findall(r'\b[A-Z]{4,}[A-Z0-9]*\b',re.sub(r'%.*','',t))[:20])
