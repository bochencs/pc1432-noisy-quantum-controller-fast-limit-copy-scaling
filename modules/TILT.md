# PC1432. A strict upper bound and an exact static criterion for the copy exponent

Use the thermal qubit of #8998, with lowering and raising rates \(a>b>0\),
and the register exponent \(R(T)\) of [CRITICAL](CRITICAL.md).
Let \(\beta=\log(a/b)\), \(q_s=(1+e^s)^{-1}\),
\(e(s)=\log2-h(q_s)\) for binary entropy h in nats, and
\(D=\log\cosh(\beta/2)\). For every fixed \(T>0\),
\[
 D\le R(T)< D+T\big((a+b)/2-\sqrt{ab}\big).                        \tag{T1}
\]
The right inequality is strict even in the supremum over all finite
sizes and all finite drive strengths. We also give a necessary and
sufficient condition for strictness on the left. It involves no
time-dependent controls. It still quantifies over arbitrary finite
matrix sizes.

## 1. Static tests and their dynamics

For \(0<p<1\), put \(\theta=p\beta\) and
\[
 t(p)=\frac1{a+b}\log\frac{1/2-q_\beta}{q_\theta-q_\beta},\qquad
 v(p)=\frac{(a+b)(q_\theta-q_\beta)}
             {\beta q_\theta(1-q_\theta)}=\frac1{t'(p)} .
\]
Take any strictly positive density matrix \(\mu\) of m qubits. In an
eigenbasis write its eigenvalues as \(\nu_i\). Put \(S_k=|0\rangle
\langle1|\) acting at site k, and assign to \((k,i,j)\) the probability
\[
 P_{kij}=\frac{\nu_i+\nu_j}{m}|(S_k)_{ij}|^2,\qquad
 X_{ij}=\frac1p\log(\nu_i/\nu_j).
\]
Indeed \(S_k^*S_k+S_k S_k^*=I\). Define
\[
 \begin{split}
 F_p(x)&=\frac{(1-e^{-(1-p)x})(a-be^x)}{1+e^{px}},\\
 A_p(\mu)&=\mathbb E_P F_p(X),\qquad
 E(\mu)=m^{-1}D(\mu\Vert I/2^m).
 \end{split}
\]
The sums do not depend on choices inside degenerate eigenspaces.

**Criterion.** \(R(T)>D\) holds if and only if there exist \(m,\mu,p\)
as above with \(t(p)<T\) and
\[
 A_p(\mu)+\frac{v(p)}{p^2}\big(E(\mu)-e(\theta)\big)>0 .              \tag{T2}
\]
Thus a strict improvement can always be obtained by a single change
of basis, a wait, its inverse and a final free bath interval, allowing
finite-duration approximations to the two basis changes. The basis may
involve a larger register than the one in (T2).

To prove necessity, for any driven state \(\rho\) on m qubits put
\[
 s(t,p)=-\frac1{mp}\log\!\big(2^{-m}\operatorname{Tr}(2^m\rho(t))^p\big),
 \qquad \mu=\rho(t)^p/\operatorname{Tr}\rho(t)^p .
\]
At \(p=0\) the continuous extension is
\(D(I/2^m\Vert\rho(t))/m\). For a fixed finite drive the state remains
positive with a uniform positive lower eigenvalue over the interval by
(C5) of CRITICAL. Trace differentiation gives
\[
                       s_p=-E(\mu)/p^2,\qquad s_t=A_p(\mu).             \tag{T3}
\]
In fact the Hamiltonian term vanishes in the trace, and a gain from j
to i at unit rate contributes
\(\nu_j(1-\exp(-(1-p)X_{ij}))/m\) to \(s_t\), including its loss.
Pairing the two directions with their rates gives precisely \(F_p\).
No differentiable eigenbasis is needed.

Let \(p(u)=t^{-1}(T-u)\) for physical time \(u\in[0,T]\).
Along this curve \(p'=-v(p)\). The derivative of s for the stationary
Gibbs product is \(v(p)e(\theta)/p^2\). The two curves of s have
the same initial value. If (T2) fails for every test, (T3) makes
the driven curve no greater than the stationary one. Integrate first
away from the endpoints and use continuity there. This proves
\(R(T)=D\).

## 2. Realizing a violating test

Fix a witness to (T2). Add a second group of ordinary single qubits
with ordering parameter \(s_2>0\). For a small fraction \(\alpha>0\)
of sites in blocks of type \(\mu\), choose \(s_2\) by
\[
        \alpha E(\mu)+(1-\alpha)e(s_2)=e(\theta).
\]
This is smooth near \(\alpha=0\), with \(s_2(0)=\theta\).
Since \(e'(s)=s q_s(1-q_s)\) and
\[
 \left.\frac{d}{ds} F_p(s/p)\right|_{s=\theta}
       =-\frac{(a+b)(q_\theta-q_\beta)}p
       =-\frac{v(p)}{p^2}e'(\theta),
\]
the derivative at zero of
\[
     \alpha A_p(\mu)+(1-\alpha)F_p(s_2/p)
\]
is exactly (T2). Fix \(\alpha\) so this average is strictly positive.

We give the details of the passage to registers to allow arbitrary
eigenbases, including entangled ones. This uses the rank ordering
argument of [STRICT](STRICT.md). Use n sites,
\(\lfloor n\alpha/m\rfloor\) complete m-blocks and single sites for
the rest. A symbol i on a block is the corresponding eigenvector of
\(\mu\), with cost \(c_i=-\log\nu_i\). A single site uses symbols
\(0,1\) with costs \(0,s_2\). A word x is a tensor product of these
vectors. Call its total cost \(C_n(x)\). Order the computational
basis by increasing Hamming weight N and map it unitarily onto these
words by increasing \(C_n\). Break ties arbitrarily. Write \(N_n(x)\)
for the Hamming weight of the preimage of x.

At equilibrium apply this unitary, wait a short fixed \(\delta>0\),
apply the inverse and then wait \(t(p)\). Take any spare time before
these operations. In the word basis the diagonal-to-diagonal
transition probabilities during the short wait form a product of
finite stochastic matrices, one per block and per single site.
The density entering this wait is diagonal in the word basis.
Off-diagonal entries after the wait make no contribution to the final
diagonal after undoing the unitary and applying the free bath. This
uses the resolved amplitude-damping qubit generator in the physical
computational basis during the final interval.

Let \(M_\delta\) be the final moment of \(\exp(\beta N)\), and \(M_0\)
its equilibrium value. By detailed balance the pullback of the
equilibrium law tilted by this weight through the final wait has
one-site excitation \(q_\theta\). Hence, writing \(Y\) for the random
output word of the short wait given input x,
\[
 \frac{M_\delta}{M_0}
 =\sum_x\frac{e^{-\theta N_n(x)}}{(1+e^{-\theta})^n}
       \mathbb E_x e^{(\beta-\theta)(N_n(Y)-N_n(x))}.                 \tag{T4}
\]

To see how ranks enter (T4), write r for a probability vector of block
frequencies and y for the frequency of ones on the single sites. The
limiting cost and entropy per site of a type are
\[
 u=\frac{\alpha}{m}\sum_i r_i c_i+(1-\alpha)s_2 y,\qquad
 H=\frac{\alpha}{m}h(r)+(1-\alpha) h(y),
\]
using Shannon entropy for the vector r. Let \(G(u)\) be the maximum H
at that cost. At interior u the unique maximizer is proportional to
\(e^{-\xi c_i}\) on blocks and has \(y=q_{\xi s_2}\), with
\(G'(u)=\xi\). The parameter-to-cost derivative is strictly negative,
since the single sites have two distinct costs and positive proportion.
For an endpoint the continuous maximum still applies. Define
\(h(z(u))=G(u)\), using \(z\le1/2\) below the uniform-mean cost
and \(z\ge1/2\) above it. If extremal costs have ties, their level
may have positive entropy. In this case rank approximation at the
exact endpoint needs care. We remove that issue below.

One can perturb \(\mu\) to have distinct eigenvalues without losing
(T2), by continuity at positive matrices. Use this perturbed test
from the start, recomputing \(\alpha,s_2\). Both extremal symbols
are then unique. Uniformly over all words,
\[
               N_n(x)/n=z(C_n(x)/n)+o(1),                            \tag{T5}
\]
with z extended continuously by constants beyond the limiting range
to allow rounding. Indeed there are polynomially many types and
their sizes have log divided by n equal to H up to \(o(1)\) uniformly.
For any sequence of costs below the uniform mean with interior limit u,
the ascending rank has exponential rate \(G(u)\). Bound it above by
the total count below or at that cost and below by types approaching
the maximizer from strictly smaller limiting costs. Use descending
ranks on the upper side. At the mean both rates are \(\log2\).
At an extreme, the corresponding small rank has exponential rate zero
by uniqueness of the extremal symbols. Comparison with the binomial
ranks proves (T5) by compactness, including the arbitrary tie choices.

Let \(u_*\) correspond to \(\xi=1\), i.e. to \(r_i=\nu_i,\ y=q_{s_2}\).
By entropy matching \(z(u_*)=q_\theta\) and \(z'(u_*)=1/\theta\).
The log probability per site of a type under the weights of (T4) is
\[
                H-\theta z(u)-\log(1+e^{-\theta})+o(1).
\]
The continuous main term is nonpositive by \(H\le h(z(u))\).
Its only zero is the indicated type, by uniqueness of the entropy
maximizer and the binary Gibbs variational inequality.

Let L count changed symbols, treating a whole block as one symbol.
Within a sufficiently small fixed neighborhood of this type and for
\(L\le\zeta n\), uniform differentiability near \(u_*\) gives for any
fixed small \(\eta>0\)
\[
 (\beta-\theta)(N_n(Y)-N_n(x))
 \le (1/p-1)(C_n(Y)-C_n(x))+\eta L+o(n).
\]
The maximum change of a cost per symbol is fixed. The exponential
moment of the two displayed explicit terms on the right factors.
For a block initially in symbol i the coefficient of \(\delta\)
in its log is
\[
 \sum_{j\ne i}\sum_{k=1}^m
  \big(a|(S_k)_{ji}|^2+b|(S_k)_{ij}|^2\big)
            \big(e^{(1/p-1)(c_j-c_i)+\eta}-1\big).
\]
The Hamiltonian makes no diagonal first-order contribution.
At the indicated type and \(\eta=0\), summing over the two species
and dividing by n gives in the limit
\(-\alpha A_p(\mu)-(1-\alpha)F_p(s_2/p)<0\).
The negative sign persists on a small neighborhood with \(\eta>0\).
The per-site remainder is \(O(\delta^2+1/n)\), since the blocks are
fixed. This part of (T4) consequently decays exponentially.

Outside the neighborhood the type mass has a strictly negative
exponential rate. For \(L\le\zeta n\) the weight consumes at most half
that rate by uniform continuity in (T5) after reducing \(\zeta\).
The probability of \(L>\zeta n\) is at most \(2^n(C\delta)^{\zeta n}\)
by independence and bounded first derivatives per block. Its weight
is at most \(e^{(\beta-\theta)n}\). Thus for small fixed \(\delta\)
with \(\delta+t(p)<T\), the log of (T4) divided by n has negative
limit superior.

Finally Jensen's inequality applied to the diagonal of the terminal
state under the uniform law bounds the reverse relative entropy of
that diagonal below by \(\beta n/2-\log M_\delta\).
This equals nD at equilibrium. Dephasing can only decrease the reverse
relative entropy, either by concavity of the log determinant or by
Hadamard's inequality. Thus the full state attains a strict improvement
for some finite n. Fix that n, and implement the two unitaries with
Hermitian logarithms in sufficiently short positive durations within
the unused time. The local baths remain on. Continuity of the terminal
positive definite state and its log determinant preserves the strict
improvement. This proves sufficiency of (T2).

## 3. Why the elementary slope bound is strict

Take \(M=(2^m\mu)^{1/2}\) and normalized matrix norms. By (E1) of
[ENTROPY](ENTROPY.md) and \(f(v)\le2v\),
\[
 E(\mu)\le\frac2m\sum_k\|[S_k,M]\|_2^2
                =2\mathbb E_P[1-\operatorname{sech}(pX/2)] .        \tag{T6}
\]
Indeed at each site expand M in the Pauli basis. The squared commutator
counts both transverse coefficients once and the longitudinal one
twice. The formula on the right follows in the eigenbasis of \(\mu\).

On the path \(p(u)=w(T-u)\), with \(w>0\) small, (T3) and (T6) give
\[
 \frac{d}{du}s(u,p(u))
 \le\sup_{x\in\mathbb R}\left[
 F_{p(u)}(x)+2w\frac{1-\operatorname{sech}(p(u)x/2)}{p(u)^2}\right].
\]
At p zero interpret the second term as \(wx^2/4\).
Uniformly for \(0\le p\le wT\) this supremum is at most
\[
                 c+w\beta^2/16+O_T(w^2),\qquad
                 c=(a+b)/2-\sqrt{ab}.
\]
Indeed for \(0\le p\le1/2\), \(F_p\) tends uniformly to minus infinity
at least exponentially in \(|x|\), while the added term is at most
\(wx^2/4\) by integrating the derivative of \(1-\operatorname{sech}\).
On any fixed compact set outside \([0,\beta]\), \(F_p\le0\).
On \([0,\beta]\) numerator and denominator give \(F_p(x)\le F_0(x)\).
Now
\[
 F_0(x)=c-\sqrt{ab}\big(\cosh(x-\beta/2)-1\big)
       \le c-\tfrac12\sqrt{ab}\,(x-\beta/2)^2 .
\]
Adding \(wx^2/4\) and maximizing the quadratic proves the stated bound.

At the starting point the stationary product gives
\[
 s(0,wT)=D-\frac{\log\cosh(wT\beta/2)}{wT}
         =D-wT\beta^2/8+O_T(w^3).
\]
Integrating and taking the supremum over all sizes and drives gives
\[
                  R(T)\le D+cT-wT\beta^2/16+O_T(w^2).
\]
The error is uniform because the scalar inequality was uniform.
A sufficiently small fixed w proves (T1).
