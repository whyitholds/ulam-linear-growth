# gate for the reader: the same sequences read with analyze.py's range theta in [1e-3, 1/2] on the 4W grid, against analysis.txt's refined th and strength
import json, re, numpy as np
J='.'
ST='data/plant/noteplant'
lo,hi=1<<21,1<<22; W=hi-lo; out={}
an={l.split()[0]:l for l in open(ST+'/analysis.txt') if not l.startswith('|')}
for l in open(J+'/work/jobs.txt'):
    tag=l.split()[0]; m=np.fromfile(f'{J}/work/seq/{tag}.bin',dtype=np.uint32).astype(np.int64); late=m[(m>lo)&(m<=hi)]
    x=np.zeros(W); x[late-lo-1]=1; F=np.abs(np.fft.rfft(x,4*W)); th=np.arange(len(F))/(4*W); ok=(th>=1e-3)&(th<=0.5); k=int(np.argmax(np.where(ok,F,0)))
    q=re.search(r'th=([\d.]+) diff=\S+ str=([\d.]+)',an[tag]); out[tag]=dict(th=float(th[k]),st=float(F[k]/len(late)),th_ref=float(q.group(1)),st_ref=float(q.group(2)))
json.dump(out,open(J+'/gate_reader.json','w'),indent=1)
bad=[t for t,v in out.items() if abs(v['th']-v['th_ref'])>1e-4 or abs(v['st']-v['st_ref'])>0.01]
print(len(out)-len(bad),'of',len(out),'agree (th within 1e-4 or strength within 0.01 of analysis.txt)'); print([(t,out[t]) for t in bad])
