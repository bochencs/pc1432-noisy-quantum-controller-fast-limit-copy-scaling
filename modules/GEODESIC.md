# PC1432. The fast-control coefficient with equally noisy thermal copies

## 1. Resources and conclusion

Fix a \(d\)-level plant, \(d\ge2\), with a specified ground vector \(o\). Put \(P=|o\rangle\langle o|\), \(Q=I-P\), also tensored with identities when needed. Use \(K\) identical helpers. All \(K+1\) sites start in the product of the same faithful nonuniform Gibbs state \(\tau\), with \(\tau o=\tau_0o\). Each has the same fixed local Lindblad generator
\[
 {\cal L}=-i[H_0,\cdot]+\sum_{\alpha}{\cal D}[L_\alpha],
 \qquad {\cal D}[L]\rho=L\rho L^*-\{L^*L,\rho\}/2,
 \qquad {\cal L}\tau=0 .
\]
The baths are independent and always present. Include the bare drift in \(H_0\), or use a common rotating frame when the dissipator is covariant. Apart from these fixed terms the only control is a predetermined measurable Hermitian drive on the entire register, of operator norm at most \(g\) at every time. Arbitrary many-body terms are allowed. This cap includes all auxiliary gates. No clean inputs, measurements, resets or instantaneous pulses are available. Write \(\epsilon_K(g,T)\) for the infimum of the terminal plant probability of \(Q\), at fixed \(T>0\).

Use fixed time units, natural logarithms and
\[
 \ell=\sum_\alpha\|L_\alpha\|^2,\qquad
 B=\sum_\alpha\|Q L_\alpha o\|^2,\qquad
 D=D(I/d\,\|\,\tau)=-\log d-d^{-1}\operatorname{tr}\log\tau>0 .
\]
For every \(c>1/D\) the following limit is uniform over \(K\ge c\log g\).
\[
             g\epsilon_K(g,T)\longrightarrow C_{\cal L}.            \tag{G1}
\]
The lower estimate holds at arbitrary \(K\). Sections 2–3 give a finite-dimensional approximation to \(C_{\cal L}\) to any accuracy, independent of the number of physical helpers. In particular
\[
 \frac{B^2}{8\ell}\le C_{\cal L}\le\frac{\pi B}{4}
\]
with the left fraction zero at \(\ell=0\). For the thermal qubit of #8998 with upward rate \(b=\Gamma p\), and more generally the star transitions in §6,
\[
                         C_{\cal L}=\frac{3\pi b}{16}.               \tag{G2}
\]
This recovers the numerical coefficient of the ideal-memory protocol in PC6974 #6605, now with an optimality proof in the equal-bath model. The equivalence to a finite variational problem for arbitrary local generators and the use of a logarithmic number of warm noisy sites are central to (G1).

## 2. A problem on a fixed time interval

Use backward, rescaled time \(u=g(T-t)\). In an auxiliary space of arbitrary finite dimension \(m\), let \(V(0)=I\) and let \(V(u)\) be a unitary path of operator speed at most one. Equivalently \(V'=-iH(u)V\) with \(\|H(u)\|\le1\) almost everywhere. Fix \(z=o\otimes e_1\), \(\psi(u)=V(u)z\), \(P(u)=V(u)PV(u)^*\). Optimize
\[
 F(u)=\sum_\alpha\|(I-P(u))L_\alpha\psi(u)\|^2,\qquad
 C_R=\inf_{m,V}\int_0^R F(u)\,du .                              \tag{G3}
\]
The ancilla in this auxiliary optimization is only a variational parameter. Section 5 constructs the corresponding physical control.

The function \(F\) lies in \([0,\ell]\), has Lipschitz constant \(4\ell\) by writing the amplitudes as \(QV^*L_\alpha Vz\), and starts at \(B\). Thus the limiting cost is at least the triangular area \(B^2/(8\ell)\). For the upper bound keep \(z\) fixed. Rotate a set of unused orthonormal ground vectors onto an orthonormal basis of \(Q(\mathbb C^d\otimes e_1)\) at speed one, simultaneously in orthogonal planes. Then \(F(u)=B\cos^2u\) through \(u=\pi/2\) and vanishes thereafter. Consequently \(C_R\) is nondecreasing and bounded by \(\pi B/4\) and defines \(C_{\cal L}=\sup_R C_R\).

For any path of cost \(J\) on \([0,R]\) take \(s\le R\) with \(F(s)\le J/R\). Enlarge the memory by \(dm\) new labels, extending the old path by the identity. At time \(s\) rotate unused ground vectors onto an orthonormal basis of the old complement \(I-P(s)\) in the old joint space. Take the rotation on the left of \(V(s)\). It fixes \(\psi(s)\). On the added interval \(F(s+v)=F(s)\cos^2 v\). At its end \(S=s+\pi/2\) the transported ground space contains the **whole** old joint space, and the anchor still lies there. Keeping the path constant now costs zero. This extension gives the rightmost estimate below. In fact,
\[
 C_R\le C_{\cal L}\le \frac{C_R}{1-e^{-4R/\pi}}\le (1+\pi/(4R))C_R .                        \tag{G4}
\]
For the sharper estimate apply the same extension at each possible cut \(s\). Write \(A(s)=\int_0^s F(u)\,du\). Then \(C_{\cal L}\le A(s)+\pi A'(s)/4\). Integrating with factor \(e^{4s/\pi}\) gives \(A(R)\ge(1-e^{-4R/\pi})C_{\cal L}\), and we take the infimum. The whole-space inclusion will protect noisy preparation before the final drive.

## 3. Dimension and computability

Let \(r\) be the number of \(L_\alpha\). Divide \([0,R]\) into \(n\) equal cells of length \(\Delta=R/n\le1\). Replace the integral by its left rectangular sum with absolute error at most \(2\ell R\Delta\). At node \(u_j\) write \(V_j=V(u_j)\). Retain the vectors
\[
 z,\quad V_j z,\quad v_{j\alpha}=V_j^*L_\alpha V_j z,\quad
 V_l v_{j\alpha}\quad (0\le j,l\le n).
\]
Let \({\cal H}\) be the joint space obtained by taking all \(d\) plant coordinates of these vectors as the spanning list for the auxiliary factor. Its auxiliary dimension is at most
\[
                d\big(2+n+r(n+1)(n+2)\big).                      \tag{G5}
\]
This space is invariant under plant matrices. We compress the successive increments \(U=V_{l+1}V_l^*\). All eigenangles of \(U\) have absolute value at most \(\Delta\), by applying the length bound on the real unit sphere to each eigenvector. Write \(U=(I-iG)(I+iG)^{-1}\) with \(G=G^*\), \(\|G\|\le\tan(\Delta/2)\). Replace \(G\) by its compression to \({\cal H}\). Whenever \(x,y=Ux\) both lie in \({\cal H}\), the identity \(G(x+y)=i(y-x)\) remains true after compression. Hence the new increment takes \(x\) to \(y\) exactly. Its principal-angle interpolation has speed at most one. Induction on \(l\) preserves all \(V_l z,V_l v_{j\alpha}\). In particular the adjoints at \(j\) recover \(v_{j\alpha}\) exactly. All sampled costs are unchanged.

Conversely any such sequence of increments interpolates to an admissible path. The minimum sampled cost in dimension (G5) therefore approximates \(C_R\) to \(2\ell R\Delta\). With computable data this is an effective compact optimization. For example write the increments as \(\exp(-i\Delta H_j)\) with \(H_j\) Hermitian contractions. An operator net of mesh \(\eta\) in each \(H_j\) costs at most \(4\ell R^2\eta\) in the sampled sum, by telescoping. One may round entries on a fine rational mesh, retain matrices bounded by \(1\) plus a rational rounding allowance, and divide by that enlarged bound. Positive semidefiniteness for these rational matrices can be tested by principal minors. Matrix exponentials have direct convergent series bounds. This construction and (G4) give an arbitrary-precision procedure without first fixing a physical controller size.

## 4. Lower bound with unrestricted helper noise

Fix \(R\) and take \(gT\ge R\). On the last \(R/g\) interval grant arbitrary joint initial states and even free helper operations. For a lower bound we can drop all helper noise if we also allow arbitrary finite memory dimension and arbitrary initial states.

Here are details of that relaxation. At each fixed physical size split the evolution into drive plus plant generator on short intervals, interlaced with the helper bath channels. The splitting converges for bounded measurable drives. On each cell both products agree through the integrated first order and the sum of the second-order errors tends to zero. The constants here may depend on physical size. Dilate each helper channel using a fresh finite register and a helper-only unitary. Commute these unitaries forward to the terminal time, conjugating the subsequent drives. They preserve their norms and commute with the plant generator and the terminal test. Purify the initial state on one more idle register. This reduces the estimate to finite unitary controls with the same plant generator. All subsequent bounds are independent of the enlarged dimension, so the splitting limit preserves them.

For a pure initial state let \(y\) be its terminal vector with the local plant generator omitted. Write \(x=\|Qy\|^2\) and denote by \(V(u)\) the omitted-noise backward propagator from the terminal time. The true terminal excitation, in this relaxed model, has the expansion
\[
 x+\frac1g\int_0^R
 \operatorname{tr}\big[(I-P(u)){\cal L}(|V(u)y\rangle\langle V(u)y|)\big]\,du
       +O((MR/g)^2 e^{MR/g}),\qquad M=2(\|H_0\|+\ell).            \tag{G6}
\]
Here \(M\) bounds the induced trace norm on every amplification. The remainder follows from the interaction-picture Dyson series. If \(x<1\), take \(z=Py/\sqrt{1-x}\) after a fixed auxiliary basis change. For \(x=1\) any unit ground vector will do. Replacing \(y\) by \(z\) under the integral costs at most \(2MR\sqrt x\) before division by \(g\). For \(z\) the Hamiltonian and both negative anticommutator terms vanish in that trace, leaving exactly \(F(u)\). Now \(gx-2MR\sqrt x\ge-(MR)^2/g\). Thus
\[
             g\epsilon_K(g,T)\ge C_R-O((MR)^2 e^{MR/g}/g)        \tag{G7}
\]
uniformly in \(K\). First take \(g\) large and then \(R\) large.

## 5. Realization with hot copies and no interruptions of their baths

Fix an extended path from §2 with old memory dimension \(m\), total memory dimension \(m'\), endpoint \(S\), and transported ground space containing the old joint space. We realize the reversed path during the last \(S/g\) units. Its input should be \(\psi(S)\). The physical preparation has two distinct requirements. The ideal input needs probability tending to one. Inputs outside the old joint space must have probability \(o(1/g)\). The second condition concerns only the auxiliary label.

### 5.1. A fixed code with a passive action on errors

Within a single block of \(m_0\) physical helpers take \(m'\) orthonormal code vectors \(v_l\) such that
\[
 \langle E v_l,Fv_j\rangle=\delta_{lj}\,c(E,F)                     \tag{G8}
\]
for the identity and all operators acting at a single site, also on different sites for \(E,F\). All dimensions here are fixed while \(g\) grows. To see existence, use the two-dimensional subspace of two basis levels per site. For one logical bit take the two nine-site vectors
\[
              ((|000\rangle\pm|111\rangle)/\sqrt2)^{\otimes3}.
\]
Any operator on at most two sites leaves a triple untouched, so the cross element vanishes. The two expectations agree because the sign is invisible on proper subcollections of each triple. This remains true with matrix elements through any higher physical levels. Take tensor products for as many logical bits as needed and keep \(m'\) labels. This is the usual Shor nine-qubit code, used here only through (G8).

Choose a fixed integer \(k\ge3\) so large that \(c(1-1/k)D>1\). Use \(k\) independent blocks. In their tensor product let \({\cal E}_1\) be the span of vectors with **at least two** blocks equal to \(v_1\), with all remaining blocks arbitrary. Its dimension is at most \(\binom{k}{2}d^{(k-2)m_0}\). Increase \(m_0\) if necessary so that \(m'\binom{k}{2}\le d^{2m_0}\), by padding each inner vector with identical extra sites.

For each other label \(l\) start with the span of vectors having at least \(k-1\) blocks equal to \(v_l\). These spaces and \({\cal E}_1\) are mutually orthogonal. The prescribed sets of positions overlap in at least one block, where the labels are orthogonal. Each has dimension at most \(\dim{\cal E}_1\) by relabeling. Fill out each of the other spaces orthogonally to this dimension, using the dimension bound above. Call them \({\cal E}_l\). The clean vectors \(w_l=v_l^{\otimes k}\) obey (G8) for errors on the combined register. For errors in distinct blocks use the product and the one-error expectations. Also \(Ew_l\in{\cal E}_l\). Equality of the Gram matrices gives a unitary identification of \({\cal E}_1\) with each \({\cal E}_l\) sending \(Ew_1\) to \(Ew_l\) simultaneously for every listed error. Extend the isometry arbitrarily between the orthogonal complements. We have obtained an isometric embedding
\[
 {\cal D}:\mathbb C^{m'}\otimes{\cal E}_1\longrightarrow
       (\mathbb C^d)^{\otimes k m_0},\qquad
 {\cal D}(e_l\otimes Ew_1)=Ew_l .                                \tag{G9}
\]
Any logical Hamiltonian acts tensored with the identity on \({\cal E}_1\) through this embedding and is zero on its unused complement. This preserves its norm, including plant couplings. A single physical helper error on a clean evolving vector acts solely on the second factor. There is no syndrome measurement or correction pulse.

### 5.2. Loading the blocks under the budget

Choose \(c'<c\) and a fixed \(\delta>0\) so that \(c'(1-1/k)(D-\delta)>1\). Use \(k\) groups of \(n=\lfloor c'\log(g)/k\rfloor\) fresh helpers. In one group a unitary can load the first \(m_0\) sites into \(v_1\) except with probability at most \(e^{-n(D-\delta)}\) in the absence of noise. Indeed in a product eigenbasis of \(\tau\), take the strings where the likelihood ratio to uniform is at least \(e^{-n(D-\delta)}\). Their uniform mass tends to zero by the law of large numbers. Their number is eventually at most \(d^{n-m_0}\). Send them to orthogonal vectors in the requested subspace and complete the unitary. The omitted Gibbs mass is bounded by the threshold itself.

Each unitary takes time at most \(\pi/g\) using its bounded Hermitian logarithm. Run the group operations consecutively. Include a separate group of \(o(\log g)\) sites whose size tends to infinity, including the plant, to load the plant into a fixed pure basis state to accuracy \(o(1)\) by the same rule. All untouched groups are initially stationary. The trace-norm error made by ignoring the local terms for each active group, including its short subsequent wait, is \(O(n/g)\) by Duhamel and trace-norm contraction. Discarding unused sites is just taking their marginal. Their later uncoupled trace-preserving evolution has no effect. At the end of these preparations the \(k\) block states are independent and each misses \(v_1\) with probability at most
\[
                 \varepsilon=e^{-n(D-\delta)}+O(n/g)
                                    =o(g^{-1/(k-1)}).
\]
The projection onto \({\cal E}_1\) is the sum of the mutually exclusive patterns with at least two blocks on their \(v_1\) lines. Hence the probability outside \({\cal E}_1\) is at most \(k\varepsilon^{k-1}=o(1/g)\), also for nondiagonal block states. The full active marginal tends in trace norm to the product of the pure plant basis state and \(w_1\). For sufficiently large \(g\) the chosen groups fit into \(K\ge c\log g\). Only the last \(O(1/g)\) part of the fixed time budget is used.

### 5.3. Final controls and the first-order expansion

Apply a logical unitary taking the pure basis input with label 1 to \(\psi(S)\), acting entirely inside the old joint space and as the identity on its complement. Allow time \(\pi/g\). Then apply the path in reverse. Both operations use the embedding (G9). For these two stages together the active physical size and the total scaled time are fixed.

With all noise omitted, every vector in the plant space tensored with \({\cal E}_1\) reaches the ground subspace. The preparation unitary stays in the old space, which \(V(S)^*\) takes to the ground space. Thus the noiseless pulled-back excitation projector kills the entire input subspace and is bounded by its orthogonal complement. Its true initial expectation is \(o(1/g)\), without a square-root loss from coherences.

Expand as in (G6) for both stages and all active generators. The remainder is \(O(g^{-2})\). In the coefficient of \(1/g\) one can use the clean product input, by trace-norm convergence. At every intermediate time the noiseless continuation sends that evolving vector to the ground space. Consequently all commutators and negative anticommutator terms vanish in the coefficient. A helper jump has zero contribution by (G9) and the continued identity action on the second factor. A plant jump during the preparation unitary stays in the old joint space and likewise has zero contribution. Only plant jumps during the reversed path remain, with cost precisely \(\int_0^S F(u)\,du\).

This proves the matching upper limit for each fixed extended path. Take near minimizers in (G3) and then use (G4). The same \(c\) works for every approximation accuracy because \(m_0\) is fixed before \(g\) tends to infinity. This proves (G1).

## 6. Closed form for resolved thermal transitions and dephasing

In (G3) adding a scalar to any \(L_\alpha\) has no effect, since \(\psi(u)\) lies in \(P(u)\). Suppose there is a list of jumps, after these shifts and any unitary mixing, such that each jump either maps into \(Q\) or maps from \(Q\) into \(P\) and annihilates \(o\). Suppose the plant matrix
\[
                   R_*=\sum_\alpha L_\alpha^* Q L_\alpha
\]
commutes with \(P\). Thus \(PR_*P=bP\), \(b=B\). Write \(a\) for the minimum eigenvalue on \(Q\). Then
\[
                    C_{\cal L}=\frac{\pi}{16}(3b+\min(a,b)).    \tag{G10}
\]
In particular these hypotheses apply to arbitrary classical transitions \(\sqrt{w_{ji}}|j\rangle\langle i|\), \(j\ne i\), with arbitrary additional diagonal jumps \(\operatorname{diag}(h_{\alpha i})\) in a basis starting at \(o\). With index 0 denoting \(o\),
\[
 b=\sum_{j\ne0} w_{j0},\qquad
 a=\min_{i\ne0}\left\{\sum_{j\ne0,i} w_{ji}
                 +\sum_\alpha|h_{\alpha i}-h_{\alpha0}|^2\right\}.
\]
Use the shifted diagonal jumps with zero ground entry. For star transitions between the ground and the other levels, with no extra dephasing, \(a=0\). The qubit with additional \(\kappa{\cal D}[Q]\) has \(a=\kappa\). Formula (G10) does not presume that transitions sharing one bath operator can be split into separate jumps.

For \(0\le u\le\pi/2\), \(\|Q\psi(u)\|\le\sin u\) by the angle bound from §3. The same bound for every initial unit vector of \(P\) gives \(\|P(u)Q\|\le\sin u\) by taking adjoints. Hence \(\|(I-P(u))y\|\ge\cos u\|y\|\) for every vector \(y\) in \(Q\). Keep just the jumps with range in \(Q\). With \(x=\|Q\psi(u)\|^2\),
\[
 F(u)\ge\cos^2u\,\langle\psi(u),R_*\psi(u)\rangle
       \ge\cos^2u\,\big(b(1-x)+ax\big)
       \ge\cos^2u\,\big(b\cos^2u+\min(a,b)\sin^2u\big).
\]
Integration gives the claimed lower bound. When \(a\ge b\) the fixed-anchor rotation of §2 attains it.

If \(a<b\), let \(e\) be a minimizing excited eigenvector. Use two distinct memory labels \(U,W\), with \(U\) the initial label. Rotate \(o\otimes U\) toward \(e\otimes W\) at unit speed. In parallel rotate fresh ground vectors toward all other members of an orthonormal basis of
\[
                Q\mathbb C^d\otimes\operatorname{span}\{U,W\}
\]
containing \(e\otimes W\). Use distinct fresh labels outside \(\{U,W\}\). The planes are orthogonal, so the norm of the simultaneous generator is one. The anchor equals \(\cos u\,o\otimes U+\sin u\,e\otimes W\). On the displayed subspace the complementary projection \(I-P(u)\) multiplies lengths by \(\cos u\). All ground-range jumps annihilate \(o\) and therefore map the anchor into the untouched line \(o\otimes W\). Thus the bound is attained pointwise up to \(\pi/2\). Keep the path constant thereafter, with zero cost.

## 7. Dependence on the copy count and the norm convention

Assume \(B>0\). Constants below may depend on the fixed plant, generator and \(T\). For each \(0<\delta<D\) there are positive constants \(c_0,C_\delta\) such that for all \(g\ge0\), \(K\ge0\),
\[
 \max\left\{(1-1/d)\,[d\lambda_{\min}(\tau)e^{-\kappa T}]^{K+1},
                \frac{c_0}{1+g}\right\}
       \le\epsilon_K(g,T)
       \le C_\delta\left(e^{-(D-\delta)K}+\frac{1}{1+g}\right),
       \quad \kappa=\|{\cal L}(I)\| .                           \tag{G11}
\]
The first term follows by comparing the state with the subsolution \((\lambda_{\min}(\tau)e^{-\kappa t})^{K+1}I\). The drive commutes with the identity. For the second, take the last interval of physical length
\[
 h=\min\{T,\ B/(8\ell(1+g)),\ 1/M,\ B/(16M^2)\}.
\]
Use (G6) with \(R=gh\), or use physical time directly, including at \(g=0\). The integrand at the ground anchor is at least \(B/2\) by the Lipschitz estimate. Minimizing \(x-2Mh\sqrt x\) costs at most \(M^2h^2\). The Dyson remainder is bounded by \((Mh)^2e^{Mh}/2\). Thus \(\epsilon_K\ge Bh/4\). In particular no number of extra helpers removes the floor at fixed total norm.

For the upper estimate, choose \(k\ge3\) and \(\delta'>0\) so \((1-1/k)(D-\delta')>D-\delta\). In §5 take \(n=\lfloor\min(K,\log(g)/(D-\delta))/k\rfloor\) throughout for \(g>1\). Load only the helpers. On the resulting logical memory a fixed unitary maps every plant vector with label 1 into the ground space, using at least \(d\) labels. Apply it in time \(\pi/g\). Noise in this last constant-size unitary costs \(O(1/g)\) directly. Initial failure costs at most \(k(e^{-n(D-\delta')}+O(n/g))^{k-1}\) as before. Since \(n=O(\log g)\), this proves (G11) for large \(g,n\), and a larger constant covers all other cases.

Consequently
\[
 \log(1/\epsilon_K(g,T))=\Theta(1+\min\{K,\log(1+g)\}).
\]
Use also the idle choice \(\epsilon_K\le1-\langle o,\tau o\rangle<1\). The logarithmic order extends the qubit law of #8998. Formula (G1) gives more information if the budget increases with size. For example \(g=g_0 K^\alpha\), \(g_0,\alpha>0\), gives error \((C_{\cal L}/g_0+o(1))K^{-\alpha}\), including the extensive cap \(\alpha=1\). A bound on each local coupling would define a different feasible set.

For completeness the fixed-budget optimum converges as \(K\to\infty\) by ignoring helpers. For positive \(g\) this limit strictly improves on the Gibbs value. Choose an excited Gibbs eigenvector \(e\) and orthogonal eigenvectors \(v,w\) of the largest and smallest Gibbs eigenvalues. For some fixed \(k_0\),
\[
 \langle e,\tau e\rangle\lambda_{\max}^{k_0}>
 \langle o,\tau o\rangle\lambda_{\min}^{k_0}.
\]
At the end of the interval couple \(e\otimes v^{\otimes k_0}\) and \(o\otimes w^{\otimes k_0}\) at strength \(g\). In the short-time expansion of the ground probability the linear coefficient vanishes. The quadratic coefficient is \(g^2\) times the positive population difference. The only mixed term applies local generators after the commutator on the stationary product. Its plant marginal vanishes because the commutator has zero helper trace and helper generators are trace preserving. Thus a short pulse suffices. More generally, as \(g\downarrow0\), uniformly in \(K\),
\[
 \operatorname{tr}(Q\tau)-\epsilon_K(g,T)
      =g\int_0^T\|i[\tau,e^{s{\cal L}^*}P]\|_1\,ds+O(g^2).         \tag{G12}
\]
Indeed, expand to first order in the drive about the free product semigroup. Stationarity and unitality of the dual on helpers give the commutator in (G12) tensored with their product state, up to sign. Trace-norm duality at each time gives the upper bound, attained at first order by the corresponding signed spectral matrix on the plant alone. The Dyson tail is at most \((2gT)^2e^{2gT}/2\), by trace-norm contraction on Hermitian matrices. If the integral vanishes, the improvement is uniformly \(\Theta(g^2)\) for \(K\ge k_0\). Indeed the preceding fixed-size pulse has positive coefficient of \(g^2\) for small fixed duration by its time expansion. This second case includes resolved transitions, diagonal dephasing and diagonal drift in the Gibbs basis.

### 7.1. Degenerate ground spaces

Let \(P\) instead be a ground projector of rank \(1\le r_0<d\) and assume the Gibbs state is scalar there. In (G3) also minimize over every unit anchor \(z\) in the range of \(P\otimes I\). Replace \(B\) by the least eigenvalue on the ground space of \(\sum_\alpha PL_\alpha^*QL_\alpha P\). The proof gives (G1) and (G3)–(G9) with these conventions. Indeed the starting integrand is at least \(B\). The fixed-anchor upper bound uses a minimizing product anchor. The extension still uses unused ground vectors. In (G5) keep the plant coordinates of the actual anchor and include a unit-sphere net in the compressed ground space. A change by \(\eta\) in the anchor costs at most \(2\ell R\eta\). The normalized ground projection in §4 is one of the allowed anchors, and the loading unitary in §5 can reach any prescribed endpoint vector in the old joint space. In (G11) replace \(1-1/d\) by \(1-r_0/d\). For \(B>0\) this gives all the order estimates above. Formula (G12) and its alternative also hold. For the weak drive pulse, use any one ground eigenvector paired with an excited eigenvector. We use (G10) only for a single target line.

## 8. Prior results and scope

Jacobs, *Twenty open problems in quantum control*, Problem 15 (arXiv:1304.0819), asks how the limit scales with the size of an equally noisy controller. Harwood, Brunelli and Serafini (arXiv:2204.00479) study a discrete collision model. Here the continuous local generators act during all operations. The model specifies their action during strong drives. It does not derive them from microscopic reservoirs.

Denis Titov, PC1432 #8998, established the qubit order, including the fixed-budget floor, short-drive gain and logarithmic sufficiency by independent majority preparations. Its §1 leaves the fast-control coefficient and convergence rate at fixed budget open. The subsolution and independent warm preparations above extend those arguments. Our loading uses a high-likelihood subspace and an error-correcting code to avoid a first-order helper cost. The criterion \(c>1/D\) is sufficient. We do not infer its necessity from (G11), or an exact fixed-budget convergence rate.

Qingyun Qian, PC6974 #6605, gave the excited-first qubit protocol achieving \(3\pi b/16\) with an ideal auxiliary, improving the proposed static protocol of Wang, Vinjanampathy, Strauch and Jacobs (arXiv:1205.3456). The last-pulse computation there explains why only jump gains matter to first order. The reply dated December 25, 2026 explicitly leaves optimality open. A budget charging only the nonlocal interaction can permit extra plant rotations, unlike the total cap in (G1). The distinction matters even in dimension two. The dilation in §4 also uses the helper-only interaction-picture reduction of PC2574 #6767, which addresses slow-control steady cooling. PC1431 #8968 treats a cold damped helper and restricted interactions for its explicit optimum. PC1427 #8973 treats sustained cooling with a cold port. None of those control classes is used for the achievability proof in §5.
