import sys,glob,re,os
sys.argv=['x','out']; 
import io,contextlib
exec(open('code/read.py').read().split("print('L a sign")[0])
R={}
for r in rows: R[(r['L'],r['a'],r['sg'],r['th'],r['ce'])]=r
def cell(r):
    if r is None: return ''
    pk=r['w'][1][0][0]
    c=r['cls']; 
    if taken(r,1): return '%s, TAKES θ₀ (Δ=%.0e, s=%.2f)'%(c,abs(pk[0]-r['th']),pk[1])
    return '%s (r=%.2f, top freq %s)'%(c,r['ratio'],'low %.0e'%pk[0])
print('| L | a | minus 2^22 (θ₀=.2718 / .3819) | minus 2^24 (θ₀=.2718) | plus 2^22 | plus 2^24 |'); print('|---|---|---|---|---|---|')
for L in (500,2000,8000):
  for a in sorted({k[1] for k in R if k[0]==L}):
    sgn='minus' if a>0 else 'minus'
    m22=[R.get((L,a,'minus',t,22)) for t in (0.2718,0.3819)]
    m24=R.get((L,a,'minus',0.2718,24)); p22=R.get((L,a,'plus',0.2718,22)); p24=R.get((L,a,'plus',0.2718,24))
    if a==0: print('| %d | 0 | %s | %s | — | — |'%(L,cell(m22[0]),cell(m24))); continue
    s22=' / '.join(('%s'%('LEVEL+TAKEN' if (x and taken(x,1) and x['cls']=='LEVEL') else ('TAKEN, '+x['cls'] if x and taken(x,1) else (x['cls'] if x else 'not run')))) for x in m22)
    print('| %d | %.2f | %s | %s | %s | %s |'%(L,a,s22,cell(m24) if m24 else '', (p22['cls'] if p22 else ''), (p24['cls'] if p24 else '')))
# consistency checks
bad=0;n=0
for r in rows:
    n+=1
    if taken(r,1)!=taken(r,2): bad+=1; print('win1/win2 disagree',r['L'],r['a'],r['sg'],r['th'],r['ce'])
print('runs',n,'win1/win2 taken disagreements',bad)
for (L,a,sg,th,ce),r in R.items():
    if sg=='minus' and th==0.2718 and (L,a,'minus',0.3819,ce) in R:
        r2=R[(L,a,'minus',0.3819,ce)]
        if (taken(r,1),r['cls'])!=(taken(r2,1),r2['cls']): print('theta disagree',L,a,ce,r['cls'],taken(r,1),r2['cls'],taken(r2,1))
# plus identical to arm?
import math
for r in rows:
    if r['sg']=='plus':
        a0=R[(r['L'],0.0,'minus',0.2718,r['ce'])] if (r['L'],0.0,'minus',0.2718,r['ce']) in R else None
        if a0 and abs(r['d']/a0['d']-1)>1e-2: print('plus differs from arm >1%',r['L'],r['a'],r['ce'],r['d']/a0['d'])
mx=max(abs(r['d']/R[(r['L'],0.0,'minus',0.2718,r['ce'])]['d']-1) for r in rows if r['sg']=='plus' and (r['L'],0.0,'minus',0.2718,r['ce']) in R)
print('max |density(plus)/density(arm)-1| over plus runs:',mx)
mxd=[abs(R[k]['w'][1][0][0][0]-k[3]) for k in R if taken(R[k],1)]
import statistics
for L in (500,2000,8000): 
    ds=[abs(r['w'][1][0][0][0]-r['th']) for r in rows if r['L']==L and taken(r,1) and r['ce']==22]
    print('L',L,'median |peak-θ0| (taken, 2^22) %.1e'%statistics.median(ds),'n',len(ds))
