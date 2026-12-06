## 1. Asymptotics for the actual two-term recursion

**PROVED** For \(p_1=p_2=1\), \(\lambda_n=\sum_{1\le k<n/2}p_kp_{n-k}\), and \(p_n=\phi(\lambda_n)\), \(\phi(z)=ze^{-z}\), put \(x=\log n\), \(X=\log N\). Then

\[
\begin{aligned}
p_n&=\sqrt{x/(\pi n)}\left(1+\frac{\log x+\log\pi}{2x}+o(x^{-1})\right),\\
2\lambda_n&=x+\log x+\log(\pi/4)+o(1),\\
\sum_{n\le N}p_n&=2\sqrt{NX/\pi}\left(1+\frac{\log X+\log\pi-2}{2X}+o(X^{-1})\right).
\end{aligned}
\]

**PROVED** The missing step in r27 is attraction to the expansion. I prove it by continuing the *actual* finite prefix and bounding the inverse of the resulting causal linear equation. The small positive kernel in that inverse controls an error whose direct convolution has growing row sum. No monotonicity, regular variation, or expansion of \(p_n\) is assumed.

### Comparison profile and certified prefix

**PROVED** Let \(m=\log M,\ M=10^6,\ K=2048\). Define
\[
\begin{gathered}
\mu=-2\log2,\quad \kappa=\pi^2/8,\quad m_2=\mu^2+\pi^2/3,\quad B=\log x+\log\pi,\quad C_0=B+\mu+\kappa,\\
D=-B^2/2+(1-\mu-\kappa)B+2\mu+\kappa+m_2/2+7\zeta(3)/4,\qquad
Q=x+B+C_0/x+D/x^2 .
\end{gathered}
\]
Use \(g(t)=\sqrt{Q(\log t)/(\pi t)}\) for \(t\ge16\) and the geometric continuation \(g(16)[g(17)/g(16)]^{t-16}\) below 16. The extra terms make the finite residual small. The kernel \(g_n=g(n)\) decreases and is log-convex on the integer lattice. To verify the signs, write \(D=-B^2/2+cB+e\), \(1<c<1.2,\ 3<e<3.3\). For \(x\ge\log16\), \(2<B<x,\ Q\ge x+B\) and
\[
Q'=1+x^{-1}+(1-C_0)x^{-2}+P x^{-3},\quad P=B^2-(2c+1)B+c-2e .
\]
Here \(0<Q'<1+2/x\), using \(Q'>1-3.4/x^2-6/x^3\). Also \(Q''\ge-4/x^2\) since \(P'-3P\ge-3B^2\), with the polynomial derivative in \(B\). Thus \(H=\log Q\) has \(0<H'<.38,\ H''>-.27\). The derivatives of \(\log g(t)\) are \((H'-1)/(2t)\) and \((1-H'+H'')/(2t^2)\). The geometric splice preserves consecutive ratio order. These signs control both quadrature and the inverse kernel.

**COMPUTED** The following outward inequalities for the canonical orbit are from `canon_enclose.py` and `canon_measure.py`. Set \(d_i=p_i-g_i\). They give
\[
\sum_{i\le M}|d_i|<3.21,\quad
\sum_{i\le K}|d_i|<2.753,\quad
\sum_{K<i\le M}|d_i|<.455,\quad
\log(M+1)\sum_{K<i\le M}|d_i|g(M+1-i)<.01795419 .
\]
On \(M/2<i\le M\), \((\log i)|p_i/g_i-1|<.000637\). On \(200000<i\le M\) the bound is .000963. The maximum width before storage was below \(2^{-221}\). Reproduce with `canon_enclose.py --limit 1000000 --bits 512 --out canon/prefix1m.csv.gz` and `canon_measure.py canon/prefix1m.csv.gz --order 2 --target 1000001 --ends 16,2048,4096,10000,20000,50000,100000,200000,500000,1000000` using Python with python-flint.

**PROVED** For the finite enclosure store integer endpoints \(L_i,U_i\) in units \(2^{-512}\), starting with the two exact ones. Positivity bounds each new pair sum by the exact convolution of the respective endpoints, in units \(2^{-1024}\). Evaluate \(\phi\) at both ends and its maximum at 1 if enclosed, and round outwards. This gives enclosure by induction, including on the increasing branch. Integer polynomial products partition pairs by the dyadic block containing the smaller summand and an aligned block of the same width containing the larger one. For a block paired with itself subtract the diagonal and halve. Both blocks finish before their first sum. Outward rounding to units \(2^{-64}\) suffices for the displayed aggregate inequalities. Their last weighted sum also bounds the same expression with \(M+1\) replaced by *any* \(n>M\). Indeed \((\log n)g(n-i)\) decreases there for each fixed \(i\le M\), by \((\log g)'(t)<-.31/t\) in the smooth part and the geometric ratio in the head.

**COMPUTED** An independent 105-decimal-digit calculation checked the first 1,024 sites. All million stored intervals have width at most \(2^{-64}\). Seven direct pair sums between 1,000,001 and 8,000,000 also lie inside the tail enclosures (`canonical_audit.py`).

### The defect over the infinite tail

**PROVED** Write \(h^{(J)}=p\) through \(J\) and \(g\) afterwards, and \(\lambda_h\) for the distinct-pair sum of \(h\). We need
\[
\lambda_{h^{(M)}}(n)>8,\qquad |x\log(\phi(\lambda_{h^{(M)}}(n))/g_n)|\le .045,\qquad
x\log(\phi(\lambda_{h^{(M)}}(n))/g_n)\longrightarrow0. \tag{1}
\]
First use \(h^{(K)}\). For \(n>M\) its central quarter of smaller summands gives \(\lambda>1.9\), since \(g(k)g(n-k)\ge 2\log(n/4)/(\pi n)\) there. For \(h^{(M)}\) the same argument with the certified factor \(.99^2\) gives \(\lambda>1\). Thus \(|(\log\phi)'|\le1\) on the ranges used to transfer convolution errors.

**COMPUTED** `tail_intervals.py` encloses the scaled log defect of \(h^{(K)}\) on the *whole real parameter intervals*, with a lattice error uniform for their integer \(n\). Runs with successive endpoints \(13.8125,18,40,128,5000,250000\) used respectively 1671, 472, 704, 669 and 729 accepted parameter boxes. Upper bounds on the absolute defect were .021996, .021970, .018843, .009612 and .007836. The first endpoint is below \(\log M\).

**PROVED** Here is the compact-interval certificate underlying those bounds. On \(k>K\), replace the half sum by the integral from \(K+1/2\) to \(n/2\). Monotonicity of \(g(t)g(n-t)\) on that interval bounds the rectangle and omitted-diagonal error by \(g(K)g(n-K)+g(n/2-1)^2\). For \(s=2\lambda\), count the exact head twice. In the integral set \(z=\log((1-t)/t),\ t=k/n,\ u=\log t,\ v=\log(1-t)\). The symmetric arcsine weight is \(w(z)=1/[\pi\cosh(z/2)]\), \(z\ge0\), and the integrand apart from this weight is \(A=\sqrt{Q(x+u)Q(x+v)}\). The upper limit is \(\ell=\log(n/(K+1/2)-1)\). Below \(x=128\) integrate \(A-x-B\), subtract the missing mass \((x+B)4\arctan(e^{-\ell/2})/\pi\), and add the two heads, giving \(d=s-x-B\). The log defect is then
\[
\tfrac{x}{2}\{\mu-d+2\log(1+(B+d)/x)-\log(Q/x)\}.
\]
Grouping the first 2048 enclosed \(p_k\)'s in bins of 64 multiplies each mass by an enclosure of \(g(n-k)\) on that bin. Above \(x=128\) integrate \(x[A-x-B-(u+v)/2]\) to \(z=100\), giving \(Z=x(s-x-B-\mu)\) up to the head and omitted tail. Their combined error is \(<10^{-7}\) for \(128\le x\le10^6\). Indeed \(w(z)\le 2e^{-z/2}/\pi\), the discarded integrals are bounded by integrating \(5x(x+z+10)w(z)\), and the discrete head is at most \(4096x\,g(e^x-K)\). Substitute \(s=x+B+\mu+Z/x\) into the same log identity. The code evaluates differences of square roots by rationalization.

**PROVED** For each parameter box, real Arb intervals enclose every quadrature term. On each \(z\)-panel of length \(l\le1/2\) use ten-point Gauss–Legendre quadrature. Its error is at most \(l^{21}V/[21\binom{20}{10}^2]\) if the integrand has modulus \(\le V\) on unit complex disks centered on the panel. This follows from the Gauss remainder and Cauchy's derivative bound. Here \(V=20(x+10)^2\) suffices for either centered integrand including \(w\). In \(|\Im z|\le1\), \(u=-\log(1+e^z),\ v=-\log(1+e^{-z})\) are analytic and have imaginary parts of magnitude at most 1. On the disks their shifted real parts exceed 6.6 below the split and 26 above it. For \(Y=\Re y>6.6,\ |\Im y|\le1\), \(|\log y+\log\pi|<.51Y\), \(|C_0(y)/y|<.54\), and \(|D(y)/y^2|<.31\). Hence \(\Re Q(y)>0\), \(|Q(y)|<2(x+1)\), so the principal roots are analytic. Also \(|\cosh(z/2)|\ge\cos(.5)\). Summing the panel remainders, enclosing the upper integration limit, and adding the lattice error bounds the continuum of parameters covered by each box. The fact that these are enclosures, rather than sample points, is essential here.

**PROVED** For the remote interval \(x\ge250000\) put \(y=1/x,\ H=\sqrt Q\). Cutting the smaller index below \(\sqrt n\) costs at most \(4096\sqrt{x/n}+6xn^{-1/4}\) in \(\lambda\), by the bounded head and \(g(k)\le\sqrt{2x/k}\) thereafter. The central sum differs from its integral by at most \(2g(\sqrt n)g(n/2)\). Twice these errors total \(<y^2\). Thus \(2\lambda\) is given, to that error, by the arcsine expectation of \(H(x+u)H(x+v)\) restricted to \(\min(u,v)\ge-x/2\). The full quadratic Taylor polynomial along \((u,v)\) has expectation
\[
Q+\mu Q'+m_2 Q''/2-\kappa Q'^2/Q .
\]
This uses \(\mathbb E u=\mu,\ \mathbb E u^2=m_2,\ \mathbb E(u^2-uv)=4\kappa\), obtained by differentiating \(\mathrm B(1/2+a,1/2+b)/\pi\) at zero. On \(z\ge x/2\), differentiating the displayed \(Q\) gives \(z\le Q\le1.001z,\ |Q'|\le2,\ |Q''|\le2/z^2,\ |Q'''|\le5/z^3\), using \(B/z<.001,\ |D|,|P|\le B^2,\ |P'|\le2B\). Consequently \(|H^{(j)}(z)|\le(2,1,2,5)_j z^{1/2-j}\) for \(j=0,\ldots,3\). The third partial derivatives of the product on the central segment are bounded by \(60/x^2\). The arcsine density gives \(\mathbb E|u|^3<44\) by splitting at \(t=1/2\) and integrating \(t^{-1/2}|\log t|^3\). The integrated cubic remainder is \(<3520y^2\). Extending the quadratic polynomial to the deleted tails costs at most \(8x(x/2+7)^3e^{-x/4}<y^2\), using its bound \(2x(1+|u|+|v|)^2\).

**PROVED** Set \(W=Q+\mu+(\mu-\kappa)y\). From \(0\le Q/x-1\le2By,\ |Q/x-1-By|\le By^2,\ |Q'-1-y|\le2By^2\), one gets \(|Q'^2/Q-y|\le(6+2B)y^2\) and \(|2\lambda-W|\le(3550+6B)y^2\). In \(G(s)=x-s+2\log s-\log Q+\log(\pi/4)\), the terms of order \(y\) cancel by \(-(\mu-\kappa)-C_0+B+2\mu=0\). More explicitly, with \(\Delta=W-Q\), use \(|\log(Q/x)-By|\le3B^2y^2,\ |\Delta/Q-\mu y|\le4By^2,\ |\Delta/Q|\le2y,\ |D|\le B^2\) in \(G(W)=\mu-\Delta-C_0y-Dy^2+\log(Q/x)+2\log(1+\Delta/Q)\). Since \(|G'|\le1\) here,
\[
|x\log(\phi(\lambda)/g_n)|=\tfrac{x}{2}|G(2\lambda)|\le(3600+15B+4B^2)/(2x)<.010 .
\]
This tends to zero. The finite-prefix and omitted-diagonal bounds are why the integral calculation applies to the actual lattice.

**PROVED** Passing from \(h^{(K)}\) to \(h^{(M)}\) adds at most .01795419 to \(x|\Delta\lambda|\) in the linear term against \(g\). In the remaining products either the correction above \(K\) meets one below \(K\), or both lie above \(K\). Then \(n\le2M\), and at least one changed parent is above \(M/2\), where \(|d_k|<1.7\,10^{-7}\). Their total scaled absolute contribution is below \(\log(2M)\,1.7\,10^{-7}(2.753+.455)<.0000081\). All finite-head changes contribute \(O(g_n)\) at infinity. The residual bounds now imply (1), because \(g_M<.00240,\ \phi(8)>.00268\) and the central-quarter lower bound excludes the small inverse branch.

### Stability of the exact recursion

**PROVED** Put \(h=h^{(M)},\ r_n=\phi(\lambda_h(n))-g_n,\ x_n=\log n\). On any finite horizon continue the original prefix by \(p_n(t)=\phi(\lambda_{p(t)}(n))-(1-t)r_n\), \(0\le t\le1\). These are continuous finite recursions, equal to \(h\) at 0. At first contact with the boundary \(|u_n|=\delta g_n/x_n\) in any coordinate, \(u=p(t)-h,\ \delta=.26\), every coordinate still satisfies its bound. Both endpoint values of \(\phi\) in the secant are within \(g_n(1\pm .306/m)\), by (1). Continuity from \(\lambda_h>8\) keeps both arguments above 8 up to contact. Since \(-\phi'(z)=\phi(z)(1-1/z)\), their negative divided difference \(a_n\), with the derivative at equal arguments, satisfies \(.854\le a_n/g_n\le1.024\). This continuation controls the nonlinear slope *at* a proposed exit.

**PROVED** For \(v_n=u_n/a_n,\ n>M\), subtraction gives \(v+Tv=F\), \(T_{nk}=g_{n-k}a_k\) for \(M<k<n\), and
\[
F_n=t r_n/a_n-\sum_{i\le M}(h_i-g_i)u_{n-i}-(u*u)_n/2
+{\bf1}_{2\mid n}\big(h_{n/2}u_{n/2}+u_{n/2}^2/2\big).
\]
Use \(u_k=0\) through \(M\) and ordinary ordered convolution in \(u*u\). The diagonal term enforces distinct summands. Write \((I+T)^{-1}=I-R\). Then \(0\le R_{nk}\le T_{nk}\) and \(\sum_kR_{nk}\le1\). In fact
\[
R_{nk}=g_{n-k}a_k-\sum_{k<i<n}g_{n-i}a_i R_{ik}.
\]
For \(n\ge k+2\), subtract \(g_{n-k}/g_{n-k-1}\) times the preceding row of this column. Increasing kernel ratios give \(R_{nk}\ge[g_{n-k}/g_{n-k-1}-g_1a_{n-1}]R_{n-1,k}\ge0\) by induction from \(R_{k+1,k}=g_1a_k\). The last inequality uses the geometric first ratio and \(a_{n-1}\le1.024g_M\). The recurrence now gives the upper bound. For the row sum solve \(v+Tv=1\): consecutive subtraction and decreasing \(g\) give \(v_n\ge(1-g_1a_{n-1})v_{n-1}\ge0\). Thus \(1-\sum_kR_{nk}\ge0\). The sign and row sum of this inverse are the stability step.

**PROVED** Two explicit norm estimates give sufficient margin. First \(g_n^2\le.413x_n/n\) for \(n\ge M\), since \(D<4\) and \(Q(x)/x\le1+B(m)/m+B(m)/m^2+4/m^3<.413\pi\). For \(S_n=\sum_k R_{nk}x_n/x_k\) use \(\gamma=3/4\). The row sum covers \(1/\gamma\) of the ratio. Only \(M<k<n^\gamma\) contribute excess, where \(n-k>M\). Substitute \(R_{nk}\le1.024(.413)\sqrt{x_nx_k/[k(n-k)]}\) and bound the decreasing sum of \((\gamma x_n-\log k)/\sqrt k\) by its integral from \(M\) to \(n^\gamma\). With \(b=(\gamma x_n-m)/2\ge0\), the excess is at most
\[
\frac{4(1.024)(.413)M^{-1/6}}{\gamma^{3/2}\sqrt{1-M^{-1/3}}}
\,e^{-b/4}\,[1-(1+b)e^{-b}]<.143 .
\]
Here \(\sqrt{1+2b/m}\le e^{b/m}\), \(1/3-1/m>1/4\), and \(e^{-b/4}(1-e^{-b})\le(4/5)5^{-1/4}\). Thus \(S_n<1.48\). Second,
\[
x_n\sum_{\substack{k+l=n\\k,l>M}}g_kg_l/(x_kx_l)<1.473 .
\]
Indeed at \(t=k/n\), \(x_n/\sqrt{x_kx_l}\le[t(1-t)]^{-1/(2m)}\). The remaining kernel \([t(1-t)]^{-1/2-1/(2m)}\) is convex, so the centered unit-mesh rectangles lie below its integral. With \(t=\sin^2\theta\) and \(\sin u\ge2u/\pi\) on \([0,\pi/2]\), the beta integral is at most \(\pi2^{1/m}/(1-1/m)\). Multiply by .413.

**PROVED** In the mixed term \(i\le M<k=n-i\) gives \(x_n/x_k<1.051\). The diagonal obeys the same logarithmic bound. The direct contribution from \(t r_n/a_n\) to \(u_n\) is exactly \(t r_n\), and \(x_n|r_n|/g_n\le1.004\rho,\ \rho=.045\). At contact these inequalities give
\[
\begin{split}
x_n|u_n|/g_n\ \le{}&1.004\rho(1+1.48\cdot1.024/.854)\\
&+1.024(1+1.48)\big[.7365\delta^2+1.051\delta(.00240)(3.21)
+1.051(.00240)^2(\delta+\delta^2/(2m))\big]<.258 .
\end{split}
\]
This contradicts \(\delta=.26\) on every finite horizon. At \(t=1\) it gives the explicit bound \(|p_n/g_n-1|<.26/\log n\) for every \(n>10^6\), including a uniform 1% guarantee above \(e^{26}\). For \(U=\limsup x_n|u_n|/g_n\), the scaled defect tends to zero by (1), and the mixed finite head and diagonal tend to zero. Each fixed column of \(R\) vanishes after multiplication by \(x_n\), since \(R_{nk}\le g_{n-k}a_k\). Using \(U+\epsilon\) on both sufficiently late quadratic factors and then letting \(\epsilon\downarrow0\) gives \(U\le1.024(1+1.48)(.7365)U^2\). Since \(U\le.26\), \(U=0\). This proves \(p_n/g_n=1+o(1/x_n)\) for the specified start.

**PROVED** Expanding \(g_n\) proves the displayed \(p_n\). The large-branch identity \(2\lambda=x-\log Q_p+\log\pi+2\log(2\lambda)-2\log2\), \(Q_p=\pi np_n^2\sim x\), first gives \(2\lambda\sim x\) and then the stated constant. Summing \(n^{-1/2}\sqrt{\log n}\) by integral comparison and integration by parts gives \(2\sqrt{NX}(1-1/X+O(X^{-2}))\). The second term sums to \(\sqrt{N/X}(\log X+\log\pi)+o(\sqrt{N/X})\) before the common factor \(1/\sqrt\pi\). The pointwise little-oh sums to \(o(\sqrt{N/X})\) by bounding its tail with an arbitrary fixed epsilon. This explains the \(-2\) in the count.

**COMPUTED** A sharper check retains the sign of the prefix correction. Every \(d_i\) for \(2048<i\le10^6\) is positive in the outward intervals. Grouping their masses and rerunning the interval integration in `canon_sharp.py` gives \(|x\log(\phi(\lambda_{h^{(M)}})/g_n)|<.008\) up to \(x=500000\). The check uses 3465, 1467, 1413 and 1572 boxes on the successive ranges with endpoints 13.8125, 18, 40, 128 and 500000.

**PROVED** For a bin \([i,j]\) and \(n\) in a box \([a,b]\), multiply its positive mass by the interval \([g(b-i),g(a-j)]\), then include the mixed-product bound .0000081 from above in the scaled sum. Both means exceed 8, so the log probability changes by this signed mean increment times a factor in \([-1,-7/8]\). Above \(x=500000\) the remote bound is below .005 and the changed prefix adds at most \(.455xg(n-M)\). Thus the contact inequality also applies with \(\rho=.008,\delta=.025\), where its right side is below .024. This gives the uniform finite-error certificate **\(|p_n/g_n-1|<.025/\log n\) for all \(n>10^6\)**, already below .182% at the cut. The signs of the finite differences are used only for this improvement.

**COMPUTED** `canon_one_percent.py` checks every integer \(3\le n\le10^6\) by outward intervals. The last errors over 1% for r27's bracketed point formula \(P\), its bracketed count formula \(C\), and the alternative point formula \(\sqrt{(x+B)/(\pi n)}\) occur at 800, 411 and 104466. The error in the last case exceeds .01 by only \(1.1084\,10^{-9}\).

**PROVED** Their respective permanent 1% thresholds are therefore **801, 412 and 104467**. For \(x\ge m\),
\[
|(P/g)^2-1|=|B^2/4-C_0-D/x|/(xQ)<.0071 .
\]
Set \(v=\log(x/m)\), so \(B=B(m)+v\). Dividing \(|B^2/4-C_0|\) by \(x^2\) gives at most \([.09+.90/(2e)+1/(4e^2)]/m^2\), since \(ve^{-2v}\le1/(2e)\). Also \(|D|/x^3\le B(m)^2/m^3\). Combining with .025/\(x\) gives \(|P/p-1|<.0055\). For the alternative root its squared ratio to \(g\) lies between \(1-[C_0(m)+.5/m]/[m(m+B(m))]\) and 1, using decreasing \(C_0(x)/x,\ D(x)\le D(m)<.5\). The same orbit bound gives error below 1%. Finally \(C'(n)=P(n)+(2-B/2)/(\sqrt{\pi n}\,x^{3/2})\); its relative discrepancy from \(P\) is \(<.0012\) since \((.12+v/2)e^{-2v}/m^2<.0012\). Over a unit interval above \(M\), \(P\) changes relatively by less than \(2/M\) by differentiation. Each new increment \(C(n)-C(n-1)\) is thus within 1% of \(p_n\). Together with the certified cumulative value at \(M\) this proves the count threshold for every later integer.

**PROVED** The same certificate gives one further coefficient for the two-term start:
\[
\pi n p_n^2=x+B+\frac{B-2\log2+\pi^2/8}{x}+o(x^{-1}).
\]
To see why the chosen \(D\) helps, expand the arcsine product one degree further. Write \(c_3=\mu\kappa-7\zeta(3)/4\) and \(d_2=\mu(1-C_0)-m_2/2-\kappa(2-B)+c_3\). The cubic contribution is \(c_3/x^2+O((1+B)/x^3)\). Indeed \(H'H''\) and \(HH'''\) give \((\mathbb E u^3-\mathbb E u^2v)/(8x^2)\) to this accuracy. Under a symmetric beta law with parameter \(a\), \(\mathbb E(u-v)^2=2\psi_1(a)\). Differentiating in \(a\) gives its covariance with \(u+v\); at \(a=1/2\), \(2\psi_2(1/2)=-28\zeta(3)\) by the reciprocal-cube series. This gives the stated \(c_3\). On the same central cut \(H^{(j)}(z)=O(z^{1/2-j})\) through order four by differentiating \(Q\), and the endpoint log moments of order four are finite. The quartic remainder is therefore \(O(x^{-3})\). Together with the quadratic expectation this yields
\[
2\lambda_h=Q+\mu+(\mu-\kappa)/x+d_2/x^2+O((1+B)^2/x^3).
\]
The finite prefix costs \(O(g_n)\). In \(G(2\lambda_h)\), the \(x^{-2}\) coefficient is \(-d_2-D+C_0-B^2/2+2(\mu-\kappa)-2\mu B-\mu^2=0\). Hence \(r_n/g_n=O((1+B)^3/x^3)=o(x^{-2})\).

**PROVED** To transfer this better defect to the orbit, weight the inverse by \(x_n^2\). Its row norm stays bounded: split at \(k=\sqrt n\), use the row mass above the split, and below it \(R_{nk}\le g_{n-k}a_k\), whose row sum times \(x_n^2\) is \(O(n^{-1/4}x_n^3)\). Also \(x_n^2\sum g_kg_l/(x_kx_l^2)\) for \(k+l=n,\ k,l>M\) is uniformly bounded by the beta-integral argument with the endpoint powers \(1/2+1/(2m)\) and \(1/2+3/(2m)\), both below 1. On a sufficiently late tail one factor \(u_k\) is bounded by \(\epsilon g_k/x_k\) by the first result. Bound the other by \(V g_l/x_l^2\), taking \(V\) as the supremum through an arbitrary finite horizon. The finitely many earlier factors contribute bounded scaled forcing, since \(x_n^2 g_n\to0\). Applying the inverse gives \(V\le C_\epsilon+C\epsilon V\), with \(C\) independent of the horizon and the tail cutoff. Choose \(\epsilon<1/(2C)\). Now \(V\) is bounded and the first weighted factor tends to zero, so the scaled quadratic forcing tends to zero. The inverse again carries vanishing input to vanishing output because each fixed column times \(x_n^2\) vanishes. Thus \(p_n/g_n=1+o(x^{-2})\), proving the extra coefficient.

**PROVED** The argument also constructs the expansion to any fixed inverse-log order for this start. Write \(Q_J=x+B+\sum_{r=1}^{J}P_r(B)x^{-r}\). Form \(S=\mathbb E\sqrt{Q_J(x+u)Q_J(x+v)}\) on the central cut, and successively cancel the coefficients of \(G(S)\). At order \(x^{-r}\), \(P_r\) enters \(S\) with coefficient 1 and neither logarithm in \(G\) uses \(P_r\) at that order. All other terms are polynomials in \(B\) and finite joint log moments. This triangular rule determines every \(P_r\) uniquely. The same Taylor argument with any fixed number of derivatives leaves error \(O((1+B)^{c_J}/x^{J+1})\) for some finite \(c_J\): the central arguments exceed \(x/2\), all log moments exist, and the cut and lattice errors decay faster than every inverse power of \(x\). Extend the new profile geometrically below its eventual region of decrease and log-convexity, and keep a sufficiently late true prefix. The first-correction theorem already gives \(|u_n|=o(g_n/x_n)\) for this profile, so the high-branch secants satisfy \(a_n/g_n\to1\). Repeat the preceding absorption argument with weight \(x^J\). Above \(k=\sqrt n\) the weighted row ratio is at most \(2^J\); the second beta endpoint exponent is now \(1/2+(J-1/2)/\log M'\), below 1 for a sufficiently large new cut \(M'\). Fixed earlier factors use the known \(O(g_n/x_n)\) bound on their late partners. This proves \(p_n/g_n=1+o(x^{-J})\) and identifies the coefficients of \(\pi n p_n^2\) through \(x^{-(J-1)}\). The numerical capture is needed only once.

---

**Addendum, 6 December 2026: two readers' remarks and one of ours, not part of the reply above.**

1. A cold reader of the note and its supplement (OpenAI's GPT, in a separate session that had not written this proof) wrote on 5 December 2026, of the step that bounds the signed mean increment (the paragraph that says "include the mixed-product bound .0000081 from above in the scaled sum"; S76 is the reader's number for that step), verbatim:

   > S76 uses a *signed* increment. For even M<n≤2M, remove $d_{n/2}g_{n/2}$ from the linear increment. In absolute value its scaled size is at most log(2M)·1.7×10⁻⁷·0.004, since n/2>M/2 and g is decreasing. Adding it to the mixed-product estimate gives log(2M)·1.7×10⁻⁷·(2.753+0.455+0.004)<0.000007923. This fits the program’s existing 0.0000081 allowance. The scan through one million and the printed thresholds therefore survive this correction.

2. The second blind reader of this proof (Claude Opus, in a separate session that had not written it; see the supplement's README) wrote on 4 December 2026, of the display \[ 2\lambda_h=Q+\mu+(\mu-\kappa)/x+d_2/x^2+O((1+B)^2/x^3). \] above, verbatim:

   > **The x⁻² coefficient:** the algebra holds, and d₂ checks numerically. One minor point: the copy writes the error as O((1+B)²/x³), but the numbers grow like about B³/x³. This is harmless, because the next line already uses (1+B)³.

3. Ours. The first remark uses \(g(M/2)\le.004\), and this page prints \(g\) only at \(M\) (\(g_M<.00240\)). With the page's own \(g\) (`canon_measure.py`, order 2, as in the command above), the program `g_values.py` of the supplement prints `g(500000) between 0.0033009999 and 0.0033010000` (stored in `g_values.txt`; its line for \(n=10^6\), `g(1000000) between 0.0023836622 and 0.0023836623`, agrees with \(g_M<.00240\)). So \(g(M/2)<.0033011<.004\), and since \(g\) is decreasing, \(g_{n/2}<.004\) for every \(n/2>M/2\).

No number of this page changes.
