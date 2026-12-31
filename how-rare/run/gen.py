# makes the figures, tables and numbers of the paper from the raw runs. output: ../tex/
import glob,re,math,os,json
from ana import *
O='../tex/'
def w(f,s): open(O+f,'w').write(s)
COL={3:'black!30',4:'blue!30!black!25',5:'blue!45!black!10!white',6:'blue!60!cyan',7:'blue!75!black',8:'blue!50!black',9:'black'}
SHADE={3:'c3',4:'c4',5:'c5',6:'c6',7:'c7',8:'c8',9:'c9'}
def f2(x): return f'{x:.2f}'
def sci(x):  # 1 in 10^x  -> readable
    v=10**x
    if v<9950: return f'{float(f"{v:.2g}"):,.0f}'.replace(',','{,}')
    e=math.floor(x+1e-9); m=10**(x-e); m=round(m,1)
    if m>=10: m/=10;e+=1
    return f'{m:.1f}\\cdot10^{{{e}}}'
def ke(n,d,s=None): return ks(n,d,s)[-1]
CASES=[(n,d) for d in (2,3,4) for n in range(3,10) if runs(n,d) and logp(n,d,L(n))]
# --- figure 1: odds in the plane
s=r'''\begin{tikzpicture}
\begin{axis}[width=.97\linewidth,height=7.4cm,xmin=0,xmax=42,ymin=-31,ytick={-30,-25,-20,-15,-10,-5,0},ymax=1,xlabel={number of collisions $k$},ylabel={$\log_{10}P(\ge k)$},
 axis lines=left,ymajorgrids,grid style={black!10},tick align=outside,tick style={black!50},label style={font=\small},tick label style={font=\small},clip=false]
'''
for n in range(3,10):
    if (n,2) not in CASES: continue
    K=ks(n,2); pts=' '.join(f"({k},{logp(n,2,k)['v']:.3f})" for k in K); l=L(n); e=K[-1]
    s+=f"\\addplot[{SHADE[n]},line width=0.9pt,mark=*,mark size=0.8pt] coordinates {{{pts}}};\n"
    s+=f"\\addplot[only marks,mark=o,mark size=3pt,line width=0.9pt,{SHADE[n]},fill=white] coordinates {{({l},{logp(n,2,l)['v']:.3f})}};\n"
    s+=f"\\node[font=\\small,anchor=north] at (axis cs:{e},{logp(n,2,e)['v']-0.2:.2f}) {{${'n=' if n==3 else ''}{n}$}};\n"
s+='\\end{axis}\n\\end{tikzpicture}\n'; w('fig_odds.tex',s)
# --- figure 2: cost against k-L in the plane
s=r'''\begin{tikzpicture}
\begin{axis}[width=.98\linewidth,height=7.0cm,xmin=-12,xmax=11,ymin=0,ymax=3.6,xlabel={collisions past the line number, $k-L$},ylabel={cost of collision $k$ (powers of ten)},
 axis lines=left,ymajorgrids,grid style={black!10},tick align=outside,tick style={black!50},label style={font=\small},tick label style={font=\small},clip=false]
\addplot[black!45,dashed] coordinates {(0,0) (0,3.6)};
'''
for n in range(3,10):
    if (n,2) not in CASES: continue
    l=L(n); K=[k for k in ks(n,2) if k>=2 and -12<=k-l<=10]
    pts=' '.join(f"({k-l},{cost(n,2,k-1,k)['c']:.3f})" for k in K)
    s+=f"\\addplot[{SHADE[n]},line width=0.9pt,mark=*,mark size=1.1pt] coordinates {{{pts}}};\n"
    e=K[-1]; s+=f"\\node[font=\\small,anchor=west] at (axis cs:{e-l+0.15},{cost(n,2,e-1,e)['c']:.3f}) {{${'n=' if n==3 else ''}{n}$}};\n"
s+='\\end{axis}\n\\end{tikzpicture}\n'; w('fig_cost.tex',s)
# --- figure 3: five balls in two, three and four dimensions
s=r'''\begin{tikzpicture}
\begin{axis}[width=\linewidth,height=5.8cm,xmin=1.5,xmax=18.5,ymin=0,ymax=4.4,xlabel={collision number $k$},ylabel={cost of collision $k$ (powers of ten)},xtick={2,4,...,18},
 axis lines=left,ymajorgrids,grid style={black!10},tick align=outside,tick style={black!50},label style={font=\small},tick label style={font=\small},clip=false,
 legend style={draw=none,font=\small,at={(0.03,0.97)},anchor=north west},legend cell align=left]
\addplot[black!45,dashed,forget plot] coordinates {(10,0) (10,4.4)};
'''
for d,st in ((2,'c8,mark=*'),(3,'cspace,mark=square*'),(4,'cfour,mark=triangle*')):
    K=[k for k in ks(5,d) if k>=2]
    s+=f"\\addplot[{st},line width=0.9pt,mark size=1.6pt] coordinates {{{' '.join(f'({k},{cost(5,d,k-1,k)[chr(99)]:.3f})' for k in K)}}};\\addlegendentry{{$d={d}$}}\n"
s+='\\end{axis}\n\\end{tikzpicture}\n'; w('fig_dim.tex',s)
def num(v): return f'{v:,}'.replace(',','{,}')
def pm(v,se,f='.2f'): return f"{v:{f}}"+(f"\\,$\\pm$\\,{max(se,.01 if f=='.2f' else .001):{f}}" if se is not None else '')
def cc(q): return pm(q['c'],q['se']) if q else '--'
def table(cols,head,lines): return '\\begin{tabular}{@{}'+cols+'@{}}\n\\toprule\n'+head+'\\\\\n\\midrule\n'+lines+'\\bottomrule\n\\end{tabular}\n'
GAP='\\addlinespace[3pt]\n'
# --- direct counting
h={}
for f in glob.glob('brute/*.txt'):
    x=open(f).read(); m=re.match(r'n=(\d) d=(\d) share=(\S+) throws=(\d+) : (.*)',x); key=(int(m[1]),int(m[2])); c=np.array([int(z) for z in m[5].split()]); T=int(m[4])
    H,TT=h.get(key,(0*c,0)); h[key]=(H+c,TT+T)
t=''; D={}
for (n,d),(H,T) in sorted(h.items(),key=lambda z:(z[0][1],z[0][0])):
    l=L(n); first=True
    if t: t+=GAP
    for k in (l-1,l,l+1,l+2):
        c=int(H[k:].sum()); a=logp(n,d,k)
        if c<3 or not a: continue
        v=-math.log10(c/T); e=1/math.sqrt(c)/math.log(10); D[f'{n},{d},{k}']=dict(count=c,T=T,direct=v,err=e,smc=-a['v'],smcse=a['se'])
        ex=int(math.log10(T)); mm=T/10**ex; TT=(f'${mm:g}\\cdot10^{{{ex}}}$' if mm>1.01 else f'$10^{{{ex}}}$')
        t+=f"{d if first else ''} & {n if first else ''} & {TT if first else ''} & {k} & {num(c)} & {pm(v,e,'.3f')} & {pm(-a['v'],a['se'],'.3f')}\\\\\n"; first=False
w('tab_direct.tex',table('rrrrrll','$d$ & $n$ & throws & $k$ & seen & direct & climbing',t)); json.dump(D,open(O+'direct.json','w'),indent=1)
# --- main table
t=''; last=2; rows={}
for n,d in CASES:
    if d!=last: t+=GAP; last=d
    l=L(n);a=logp(n,d,l);b=cost(n,d,l-1,l);c=cost(n,d,l,l+1);m3=cost(n,d,l,l+3);m6=cost(n,d,l,l+6); tm=m3 or (c if n==3 else None)
    rows[f'{n},{d}']=dict(L=l,runs=a['runs'],M=a['M'],v=a['v'],se=a['se'],cL=b['c'],cL1=c and c['c'],m3=m3 and m3['c'],m6=m6 and m6['c'],last=ks(n,d)[-1])
    ti=num(round(float(f"{10**tm['c']:.2g}"))) if tm else '--'
    t+=f"{d} & {n} & {l} & {a['runs']} & {pm(-a['v'],a['se'])} & {cc(b)} & {cc(c)} & {cc(m3)} & {cc(m6)} & {ti}\\\\\n"
w('tab_main.tex',table('rrrrrrrrrr','$d$ & $n$ & $L$ & runs & $-\\log_{10}P(\\ge L)$ & $c_L$ & $c_{L+1}$ & mean of 3 & mean of 6 & times rarer',t)); json.dump(rows,open(O+'rows.json','w'),indent=1)
# --- other shares
t=''; prev=None; one=lambda q:f"{q['c']:.2f}" if q else '--'
for (n,d,sh) in sorted([z for z in R if any(q[:2]==z[:2] and q[2]!=SH[z[1]] for q in R) and logp(z[0],z[1],L(z[0]),z[2])],key=lambda z:(z[1],z[0],-z[2])):
    l=L(n)
    if prev and prev!=(n,d): t+=GAP
    t+=f"{d if prev!=(n,d) else ''} & {n if prev!=(n,d) else ''} & {sh:.6g} & {len(runs(n,d,sh))} & {-logp(n,d,l,sh)['v']:.2f} & {one(cost(n,d,l-1,l,sh))} & {one(cost(n,d,l,l+1,sh))} & {one(cost(n,d,l,l+3,sh))}\\\\\n"; prev=(n,d)
w('tab_dilute.tex',table('rrlrrrrr','$d$ & $n$ & $\\varphi$ & runs & $-\\log_{10}P(\\ge L)$ & $c_L$ & $c_{L+1}$ & mean of 3',t))
# --- three ways to the same numbers
X2=json.load(open('second.json')); t=''; prev=None
for n,d in ((4,2),(5,2),(6,2),(7,2),(8,2),(5,3)):
    for k in range(L(n),L(n)+7):
        a=logp(n,d,k); o=logp(n,d,k,off=True); q=X2.get(f'{n},{d},{k}')
        if not a or not (o or q): continue
        if prev and prev!=(n,d): t+=GAP
        ro=min([a['roots']]+([o['roots']] if o else [])+([q['fam']] if q else [])); sec=f"{-q['second']:.2f}" if q else '--'
        t+=f"{d if prev!=(n,d) else ''} & {n if prev!=(n,d) else ''} & {k} & {pm(-a['v'],a['se'])} & {pm(-o['v'],o['se']) if o else '--'} & {sec} & {num(ro)}\\\\\n"; prev=(n,d)
w('tab_three.tex',table('rrrlllr','$d$ & $n$ & $k$ & main runs & without relatives & second program & first throws',t))
# --- forecasts
def P(n,d,k): a=logp(n,d,k,minroots=1); return (-a['v'],a['roots']) if a else None
def C(n,d,a,b): q=cost(n,d,a,b,minroots=1); return (q['c'],q['roots']) if q else None
def c17():   # the repeats of five balls in d=4 were planned to stop at 16, so only runs that went for 17
    rs=[r for r in runs(5,4) if 17 in r['lp']]; return pool(rs,16)-pool(rs,17),sum(r['roots'][17] for r in rs)
F=[('seven discs, $-\\log_{10}P(\\ge21)$',13.7,14.5,P(7,2,21)),('seven discs, mean cost from 21 to 31',1.2,1.4,C(7,2,21,31)),
('eight discs, $-\\log_{10}P(\\ge28)$',17.8,19.0,P(8,2,28)),('eight discs, mean cost from 28 to 38',.98,1.22,C(8,2,28,38)),
('five balls, $d=4$, mean cost from 10 to 16',1.75,2.05,C(5,4,10,16)),('five balls, $d=4$, cost of collision 17',3.3,99,c17()),
('six balls, $d=4$, mean cost from 15 to 20',1.40,1.70,C(6,4,15,20)),
('nine discs, $-\\log_{10}P(\\ge36)$',21.75,22.75,P(9,2,36)),('nine discs, mean cost from 36 to 46',.69,.89,C(9,2,36,46)),
('seven balls, $d=3$, $-\\log_{10}P(\\ge21)$',19.4,20.4,P(7,3,21)),('seven balls, $d=3$, mean cost from 21 to 27',1.18,1.42,C(7,3,21,27))]
t=''; out=[]
def ratio(n,d): l=L(n); return cost(n,d,l,l+1,minroots=1)['c']/cost(n,d,l-1,l,minroots=1)['c'], logp(n,d,l+1,minroots=1)['roots']
F+=[('nine discs, $c_{37}/c_{36}$',-99,1.15,ratio(9,2)),('seven balls, $d=3$, $c_{22}/c_{21}$',-99,1.15,ratio(7,3))]
for nm,lo,hi,q in F:
    fc=f'at least {lo:.2f}' if hi==99 else f'at most {hi:.2f}' if lo==-99 else f'{lo:.2f} to {hi:.2f}'
    if q is None: t+=f'{nm} & {fc} & not reached & & \\\\\n'; out.append((nm,'no value')); continue
    v,ro=q; ok=lo<=v<=hi; near=min(abs(v-lo),abs(v-hi))<=.15*(hi-lo); word='held' if ok else 'missed narrowly' if near else 'missed'
    if nm.startswith(('eight discs, mean','nine discs, mean')) and ok: word='held (see text)'
    vs=f'{v:.2f}'
    if not ok and lo<=float(vs)<=hi: vs=f'{v:.3f}'
    t+=f"{nm} & {fc} & {vs} & {num(ro)} & {word}\\\\\n"; out.append((nm,lo,hi,round(v,3),ro,word))
t+=f"four discs, odds against a seventh after six & one in 450 & one in {D['4,2,6']['count']/D['4,2,7']['count']:.0f} & (counted) & held\\\\\n"
w('tab_fore.tex',table('llrrl',' & forecast & measured & first throws & ',t))
# --- all values
AC=[(n,d) for n,d in CASES]; nd={d:sum(1 for q in AC if q[1]==d) for d in (2,3,4)}
hd=' & '.join(['']+[f'\\multicolumn{{{nd[d]}}}{{c}}{{$d={d}$}}' for d in (2,3,4)])+'\\\\\n'; pos=2
for d in (2,3,4): hd+=f'\\cmidrule(lr){{{pos}-{pos+nd[d]-1}}}'; pos+=nd[d]
hd+='\n$k$ & '+' & '.join(f'$n={n}$' for n,d in AC); t=''
for k in range(1,max(ks(n,d)[-1] for n,d in AC)+1):
    row=[]
    for n,d in AC:
        a=logp(n,d,k); z=f"{abs(a['v']):.2f}" if a else ''
        if a and a['roots']<300: z=f'\\textit{{{z}}}'
        if a and k==L(n): z=f'\\textbf{{{z}}}'
        row.append(z)
    t+=f"{k} & "+' & '.join(row)+'\\\\\n'
w('tab_all.tex',table('r'+'r'*len(AC),hd,t))
if __name__=='__main__':
    for k,v in rows.items(): print(k,{a:(round(b,3) if isinstance(b,float) else b) for a,b in v.items()})
    for o in out: print(o)
