# the second program (levels fixed in advance, no relatives) against the main one. All its fixed-level passes, weighted by throws.
import re,glob,math,collections,json,os
from ana import *
P=collections.defaultdict(list)
for f in sorted(glob.glob(HERE+'/second/w*.txt')+glob.glob(HERE+'/second/big*.txt')):
    cur=None; w42='w42' in f   # this one was made with share 0.00625
    for l in open(f):
        m=re.match(r'SPLIT n=(\d) d=(\d) gap=\S+ NP=(\d+).* (pilot|fixed)',l)
        if m:
            cur=dict(NP=int(m[3]),lp={},fam={},f=os.path.basename(f)) if m[4]=='fixed' else None
            if cur: P[int(m[1]),int(m[2]),.00625 if w42 else SH[int(m[2])]].append(cur)
        m=re.match(r'\s+k>=(\d+) log10P=(\S+) surv=\d+ families=(\d+)',l)
        if m and cur is not None: cur['lp'][int(m[1])]=float(m[2]); cur['fam'][int(m[1])]=int(m[3])
out={}
for (n,d,s),ps in sorted(P.items(),key=lambda z:(z[0][1],z[0][0])):
    print('n',n,'d',d,'share',s,'passes',[(p['NP'],p['f'],max(p['lp'],default=0)) for p in ps])
    for k in range(L(n)-2,L(n)+12):
        if any(k not in p['lp'] for p in ps): break
        fam=sum(p['fam'][k] for p in ps); w=sum(p['NP'] for p in ps); v=math.log10(sum(p['NP']*10**p['lp'][k] for p in ps)/w); a=logp(n,d,k,s)
        if not a or fam<100: break
        out[f'{n},{d},{k}'+('' if s==SH[d] else f',{s}')]=dict(second=v,main=a['v'],fam=fam); print(k,'second %.2f main %.2f diff %+.3f fam %d'%(v,a['v'],v-a['v'],fam),[p['lp'][k] for p in ps])
json.dump(out,open(HERE+'/second.json','w'))
