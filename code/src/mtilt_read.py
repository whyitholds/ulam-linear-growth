# reader for out/L*_e*.txt : class (by the note's dose-table rule), strongest frequency, strength
import sys, glob, re, os
REF='data/closure/out26.txt'
ref={}
for l in open(REF):
    t=l.split()
    if t[0]=='oct': ref[int(t[1])]=float(t[2])/2**int(t[1])   # curve density by doubling (recursion from {1,2})
def parse(fn):
    o={};w={};hdr=None
    for l in open(fn):
        t=l.split()
        if t[0]=='tilt': hdr=t
        elif t[0]=='oct': o[int(t[1])]=float(t[2])
        elif t[0]=='win':
            pk=[(float(x.split(':')[0]),float(x.split(':')[1])) for x in t[7:10]]
            w[int(t[1])]=(pk,float(t[-1]))
    return hdr,o,w
def cls(o):
    j=max(o); d={k:o[k]/2**k for k in o}
    ratio=d[j]/d[j-1]; within=abs(d[j]/ref[j]-1)<0.10 if j in ref else None
    last4=[d[k]/ref[k] for k in range(j-3,j+1)]
    if within: c='curve'
    elif ratio>0.9: c='LEVEL'
    else: c='dec-off'
    return c,ratio,d[j]/ref[j],d[j]
def key(fn):
    m=re.match(r'L(\d+)_a([\d.]+)_(minus|plus)_t([\d.]+)_e(\d+)\.txt',os.path.basename(fn)); return m.groups()
rows=[]
for fn in sorted(glob.glob(sys.argv[1]+'/L*_e*.txt')):
    L,a,sg,th,ce=key(fn); hdr,o,w=parse(fn); c,ratio,rr,dl=cls(o)
    rows.append(dict(L=int(L),a=float(a),sg=sg,th=float(th),ce=int(ce),cls=c,ratio=ratio,rel=rr,d=dl,w=w))
# arm floor: a=0 top-peak strength per (L,ce,window)
arm={}
for r in rows:
    if r['a']==0: arm[(r['L'],r['ce'],1)]=r['w'][1][0][0][1]; arm[(r['L'],r['ce'],2)]=r['w'][2][0][0][1]
def taken(r,win):
    pk=r['w'][win][0][0]; dist=abs(pk[0]-r['th'])
    return dist<3e-4 and pk[1]>3*arm[(r['L'],r['ce'],win)]
print('L a sign th ce | class last-ratio d/curve d | win1: top-peak th dist strength (at_th0) taken | win2: same')
for r in sorted(rows,key=lambda r:(r['ce'],r['L'],r['th'],r['a'],r['sg'])):
    s='%5d %4.2f %5s %.4f e%d | %-7s %.3f %6.2f %.2e |'%(r['L'],r['a'],r['sg'],r['th'],r['ce'],r['cls'],r['ratio'],r['rel'],r['d'])
    for win in (1,2):
        pk,a0=r['w'][win]; p0=pk[0]
        s+=' %.6f %.1e %.3f (%.3f) %s |'%(p0[0],abs(p0[0]-r['th']),p0[1],a0,'TAKEN' if taken(r,win) else '-')
    print(s)
print('\nsummary per (ce,L,sign,a): counts over theta0 in {0.2718,0.3819} of  TAKEN(win1) and LEVEL')
from collections import defaultdict
S=defaultdict(lambda:[0,0,0])
for r in rows:
    k=(r['ce'],r['L'],r['sg'] if r['a']>0 else 'arm',r['a']); S[k][0]+=1; S[k][1]+=taken(r,1); S[k][2]+=(r['cls']=='LEVEL')
for k in sorted(S): print(k,'n=%d taken=%d level=%d'%tuple(S[k]))
