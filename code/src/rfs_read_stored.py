# part (2): from the stored outputs only. For each stored recursion model_<n>.txt of data/growth_a2 (the runs from {1,2} are not in the package) and its sequence <n>.txt:
# the recursion's class and level on its top two doublings against the sequence's at the same doublings; the sequence's own stored strongest line.
import re, glob, os, json
D='data'
def octs(f): return {int(l.split()[1]):float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
cur={j:v/2**j for j,v in octs(D+'/closure/out26.txt').items()}
for j in range(25,32): cur[j]=cur[j-1]*0.72   # beyond out26's last doubling: the curve's stored factor 0.7157..0.7237 per doubling (ref_grow_ratios.txt), 0.72 used      # the 1971 recursion from p(1)=p(2)=1 (its own output, no term of U(1,2))
def cls(d,j):  # the sweep's rule, with the curve read from closure/out26.txt at the doubling (it equals the sweep's U at j = 20, 21)
    if d[j]<=0 or d[j-1]<=0 or d[j]<1e-6: return 'DIES'
    if all(abs(d[i]/cur[i]-1)<=0.10 for i in (j-1,j)): return 'CURVE'
    return 'FLAT' if d[j]/d[j-1]>0.9 else 'OTHER'
def rcls(d,j):  # by the factor of the top doubling alone (the curve of rule s=1 is not the curve of the other rules)
    if d[j]<=0 or d[j]<1e-6: return 'DIES'
    q=d[j]/d[j-1]; return 'DEC' if q<=0.85 else ('FLAT' if q>0.9 else 'OTHER')
rows=[]
for mf in sorted(glob.glob(D+'/growth_a2/model_*.txt')):
    n=os.path.basename(mf)[6:-4]; sf=D+'/growth_a2/%s.txt'%n
    if not os.path.exists(sf): continue
    mo=octs(mf); so=octs(sf); head=open(mf).readline().split(); L=int(head[8]); basis=head[4]; s=int(head[2])
    jm=max(j for j in mo if 2**j>=2*L)           # the recursion's top complete doubling
    js=max(so)                                    # the sequence's own top complete doubling
    jm=min(jm,js)                                 # the common top doubling (a few small-set runs stop below the recursion's height)
    dm={j:mo[j]/2**j for j in mo}; ds={j:so[j]/2**j for j in so}
    r=dict(name=n,s=s,basis=basis,L=L,j=jm,rec_cls=cls(dm,jm),rec_rcls=rcls(dm,jm),rec_d=dm[jm],rec_ratio=dm[jm]/dm[jm-1] if dm[jm-1]>0 else float('nan'),
      seq_cls_same_j=cls(ds,jm),seq_rcls_same_j=rcls(ds,jm),seq_rcls_own_top=rcls(ds,js),seq_d=ds[jm],seq_ratio=ds[jm]/ds[jm-1],seq_top_j=js,seq_cls_own_top=cls(ds,js),seq_d_own_top=ds[js])
    m=re.search(r'top line ([\d.]+) at theta ([\d.]+) \(([^)]*)\)',open(sf).read()); r['seq_line']=(float(m.group(1)),float(m.group(2)),m.group(3)) if m else None
    rows.append(r)
json.dump(rows,open('./stored_read.json','w'),indent=1)
for r in rows: print('%-14s s=%d %-14s j=%d rec %-5s/%-5s d=%.3e ratio %.3f | seq@j %-5s/%-5s d=%.3e ratio %.3f | own top j=%d %-5s/%-5s | line %s'%(r['name'],r['s'],r['basis'],r['j'],r['rec_cls'],r['rec_rcls'],r['rec_d'],r['rec_ratio'],r['seq_cls_same_j'],r['seq_rcls_same_j'],r['seq_d'],r['seq_ratio'],r['seq_top_j'],r['seq_cls_own_top'],r['seq_rcls_own_top'],r['seq_line']))
