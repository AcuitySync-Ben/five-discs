# what do the saved throws look like around the line number? makes shapes.json
import glob,re,os,subprocess,json,collections
SH={2:'0.1',3:'0.0316',4:'0.01'}; S=collections.defaultdict(list); nf=collections.Counter()
import concurrent.futures as cf
def one(f):
    b=os.path.basename(f); m=re.match(r'd(\d)_n(\d)',b); d,n=int(m[1]),int(m[2]); s=re.search(r'_s([\d.]+)_',b); 
    if s and s[1]!=SH[d]: return None
    L=n*(n-1)//2; lines=[l for l in open(f) if L-3<=int(l.split(' ',1)[0] or 0)<=L+6 and len(l.split())==2*d*n+1]
    o=subprocess.run([f'./shape{d}',str(n)],input=''.join(lines),capture_output=True,text=True).stdout.split('\n')
    return (n,d,[(int(l.split(' ',1)[0]),)+tuple(map(float,x.split())) for l,x in zip(lines,o)])
def done(f): return f.startswith('oldsmp') or re.search(r'^end',open(f[:-4]+'.txt').read(),re.M)   # finished runs only
fs=[f for p in ('oldsmp','new','set','off','off2') for f in glob.glob(p+'/*.smp') if os.path.getsize(f) and done(f)]
with cf.ThreadPoolExecutor(2) as ex:
    for r in ex.map(one,fs):
        if r: S[r[0],r[1]]+=r[2]; nf[r[0],r[1]]+=1
out={}
for (n,d),v in sorted(S.items(),key=lambda z:(z[0][1],z[0][0])):
    L=n*(n-1)//2
    for k in range(L-2,L+5):
        q=[x for x in v if x[0]==k and x[1]>=k]
        if len(q)<30: continue
        P=sum(x[3] for x in q)/len(q); offs=sorted(x[4] for x in q); pairs=sum(x[2] for x in q)/len(q)
        out[f'{n},{d},{k-L}']=dict(N=len(q),path=P,off=offs[len(q)//2],pairs=pairs,exact=sum(x[1]==k for x in q)/len(q),files=nf[n,d],bad=sum(1 for x in v if x[3]==1 and x[1]>L))
json.dump(out,open('shapes.json','w'),indent=0)
for k,v in out.items(): print(k,{a:round(b,3) for a,b in v.items()})
print('all throws',sum(len(v) for v in S.values()))
