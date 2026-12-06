# untilted random initial sets (each n in [1,L] kept w.p. 1/2): the most negative real part of the normalised Fourier
# coefficient, min over theta in [0.05,0.49], per draw; the tilt a puts in -a/2 (note's convention)
import numpy as np, sys
rng=np.random.default_rng(12345)
for L in (500,2000,8000):
    M=1<<16; th=np.arange(M//2+1)/M; ok=(th>=0.05)&(th<=0.49)
    m=[]
    for _ in range(300):
        x=(rng.random(L)<0.5).astype(float); n=x.sum()
        z=np.fft.rfft(np.concatenate([[0],x]),M)   # sum_n x_n e^{-2 pi i th n}: real part same as +
        m.append(-(z.real[ok]/n).min())
    m=np.array(m); print(L,'most negative Re coef (as -a/2): median %.3f  5%%-95%% %.3f-%.3f  -> equivalent a = %.2f (median)'%(np.median(m),*np.percentile(m,[5,95]),2*np.median(m)))
