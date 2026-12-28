# PC1432 and PC6974. Independent verification

I checked [GEODESIC](modules/GEODESIC.md) e3c63251cdb6,
the companion local-rotation analysis 32979b1fb381 and
[CRITICAL](modules/CRITICAL.md) 3bab5923268f. The card references
are the published OpenPhysics Commons statements for PC-1432 and PC-6974.
I used the published proofs and issue discussions of #8998, #6605,
#6767, #8968 and #8973, and the text of Jacobs 1304.0819, Problem 15.
I find no mathematical obstruction in those versions under their
specified conventions. The checks below are analytic.

## 1. The quantifiers

PC1432 asks for bounds and size scaling with identical local systems,
identical independent Markov baths and specified controls. The theorem
models a fixed generator throughout each pulse. The Gibbs product is
stationary without the drive. The Gibbs state is faithful and nonuniform.
The cap is on the operator norm of the whole additional Hamiltonian.
This allows many-body interactions. It does not model a bound on the
sum of edge strengths or a circuit-depth restriction. Equally noisy
copies in a discrete collision model need not permit these operations.

The formula gives the coefficient as the budget grows, uniformly above
the stated size threshold, with matching logarithmic orders more
generally if \(B>0\). At fixed positive budget it bounds the limiting
error away from zero for \(B>0\) and proves strict improvement over
the equilibrium value. It leaves the exact approach to that plateau
open. The constant \(c>1/D\) of GEODESIC is sufficient. CRITICAL sharpens
the threshold under its jump algebra hypothesis.

For a possibly degenerate ground eigenspace, GEODESIC as checked tests
one specified vector. One can instead use its physical orthogonal
projector P of rank \(1\le r<d\) in (G1)–(G9) and (G11). Optimize z over
the entire unit sphere of \(\operatorname{ran}(P\otimes I)\) in (G3).
Use for B the smallest eigenvalue of
\(P\sum_\alpha L_\alpha^\dagger QL_\alpha P\) restricted to P.
The upper triangle rotation starts at a minimizing eigenvector.
The lower bound of (G6) now uses the actual projected vector, with
no assumption of a product anchor. The compression includes that z.
For a finite search, include a net in the fixed sphere for z. The
sampled sum changes by at most \(2\ell R\) times the anchor error.
The new labels still supply enough ground vectors to protect the whole
old space. The loaded input can be rotated to an entangled anchor
inside that space. The dimension fraction in (G11) and (C2) is
\(1-r/d\). The condition \(B>0\) needs a separate check here. Generation
of the full local algebra excludes an invariant line for rank one, but
a higher-rank subspace can contain a vector with all its immediate jump
images inside it. The formula (G10) was checked for a single target.

## 2. Dimension compression and the lower bound

The amplitude \(QV^*L_\alpha Vz\) has norm at most \(\|L_\alpha\|\)
and speed at most \(2\|L_\alpha\|\). This gives the stated \(4\ell\)
Lipschitz bound and \(B^2/(8\ell)\) by the initial triangle. At time s
the fresh ground vectors are orthogonal to the old joint space.
Rotating them to a basis of the old bad subspace fixes the current
anchor and leaves a fraction \(\cos^2 v\) of the old squared residual.
This proves the multiplicative cutoff (G4) even when the infimum is
unattained. If B vanishes the constant path already has zero cost.

The node count prior to taking plant components is at most
\(1+(n+1)+r(n+1)+r(n+1)^2\), now with r denoting the jump count.
For each eigenvector of an increment the real unit-sphere distance to
its image is the absolute principal eigenangle. Hence the Cayley
compression is valid for the indicated cell size. The equation
\(G(x+y)=i(y-x)\) has the correct sign and survives orthogonal
compression when both vectors lie in the product span. Applying it
successively to z and every retained inverse image proves exact
agreement at every sample. Padding the auxiliary dimension by unused
labels costs nothing. The sampled optimum can consequently be bounded
by finite nets with (G4) controlling the infinite horizon.

For bounded measurable drives the history-dependent integrals on one
short cell have the same first-order term in the split product and
the true evolution. The trace-norm difference is \(O(h^2)\) at fixed
register size. Dilation of a helper channel can retain all environments.
Moving those unitaries to the terminal end preserves the control norm
and the plant dissipator. This step is performed before taking any
large-size limit. The bound for a single plant generator on every
amplification follows from \(\|AXB\|_1\le\|A\|\|X\|_1\|B\|\).
After purification, the trace distance in the first-order term is
exactly \(2\sqrt x\), including the orthogonal case. The backwards
propagator has speed at most one after rescaling, regardless of the
sign convention for its generator. On the projected anchor the
commutator and the two loss terms pair to zero with the terminal bad
projector. No splitting of a jump into its transition entries is
permitted in this step. Completing the square loses only \((MR)^2/g\)
in the scaled bound.

## 3. Warm loading under one cap

The nine-site code checks matrix elements of products \(E^*F\)
supported on at most two sites. An untouched triple kills the cross
term, and every affected triple has sign-independent proper marginals.
Taking matrix elements through the two physical levels on each site
allows arbitrary local jumps, including leakage to higher levels.
Tensor products and common padding preserve these identities.

The label-1 sector requires two successful blocks. Each other label
requires at least \(k-1\) successes before padding its space. Two such
patterns for distinct labels have conflicting prescriptions on a
common block, including when \(k=3\). The dimension test is
\(m'\binom{k}{2}d^{(k-2)m_0}\le d^{km_0}\). Equality of the inner
Gram matrices defines an isometry even with linearly dependent errors,
since any relation has identical squared norm on all labels. This also
handles a superposition with the plant. The encoded Hamiltonian is a
restriction to the image of a tensor product with an identity and zero
on the orthogonal complement. Its operator norm is unchanged.

The likelihood threshold uses the reverse relative entropy. Under
uniform sampling the per-site log likelihood ratio has mean \(-D\).
The accepted fraction thus tends to zero, enough to fit a target of
fixed codimension factor \(d^{m_0}\). The discarded Gibbs mass is
bounded by the threshold. Each loading operation is deterministic and
lasts at most \(\pi/g\), with one active operation at a time. The
post-loading waits are \(O(1/g)\) and the per-group norm penalty is
\(O(n/g)\). The groups remain in a product since their controls act
separately. Their failure probabilities give the union bound
\(k\varepsilon^{k-1}\). This argument concerns actual projections and
allows coherent loading errors. An additional sublogarithmic plant
group fits in the positive slack \(c-c'\).

Two different error requirements are essential. Outside logical label
1 the probability is \(o(1/g)\). The pulled-back noiseless projector
annihilates the entire label-1 input, so off-diagonal terms cannot turn
this into a square-root loss. The remaining active state need only be
\(o(1)\) from the clean product in trace norm. In the first-order term
this replacement costs \(o(1/g)\) because the final register and scaled
duration are fixed. Every helper gain on the clean path affects only
the syndrome. Every plant gain in the preparatory unitary stays in the
old space. All gains in the final reverse path give exactly (G3).
The order of limits fixes the variational accuracy before increasing g.

## 4. Closed form and weak control

The estimate \(\|(I-P(u))y\|\ge\cos u\|y\|\) applies to all y in Q.
The jumps in (G10) with ground range contribute zero to \(R_*\).
Dropping them is valid for the lower estimate. The minimizing
eigenvector in Q may be a coherent combination of levels. The
disjoint-plane upper construction preserves the untouched line at W
and gives exactly the cosine factor on the required excited space.
The integrals of \(\cos^4 u\) and \(\sin^2 u\cos^2 u\) over a quarter
period are \(3\pi/16\) and \(\pi/16\). Shifting a jump by a scalar
does not change the projected residual. This proves the formula with
its stated representation hypothesis.

For (G11) the identity subsolution has the correct sign on every site.
The last interval incurs the loss
\((1+e/2)M^2h^2\le(1+e/2)Bh/16<Bh/4\) in the physical error after
completing the square. On the upper side the floor of the group size
changes an exponential only by a fixed factor. The inequalities
\(k\ge3\) and \(n=O(\log g)\) control the polynomial noise terms.

For general local generators one can classify weak-drive improvements.
The uniformly valid first variation for the improvement in ground
probability at fixed T is
\[
 g\int_0^T\|i[\tau,e^{s{\cal L}^*}P]\|_1\,ds+O((gT)^2).
\]
Indeed the free trajectory is stationary, the free test evolves on
the plant alone, and the tensor factor \(\tau^{\otimes K}\) has trace
norm one. The maximizing sign matrix with the appropriate overall
sign acts on the plant alone, and the remainder is bounded by
\((2gT)^2e^{2gT}/2\). If the integral vanishes, the last short pulse in
§7 gives a strictly positive quadratic coefficient at a sufficiently
small fixed duration for all \(K\ge k_0\). The commutator has zero
helper trace, so the mixed term at second order in duration vanishes.
This proves the weak-drive dichotomy for the full allowed drive ball.

## 5. The two interpretations of the PC6974 cap

In the canonical interpretation the interaction's two partial traces
vanish. A moving helper frame absorbs the pure helper generator.
A negative direct summand on an unused auxiliary flag cancels the
remaining auxiliary trace without changing the operator norm or the
occupied dynamics. One must keep the plant trace condition in (L1)
because the corresponding nonlocal control already excludes pure
helper terms. In the alternative convention the cap is on a chosen
bounded term and separate local terms are free. Then (L1) may drop its
trace condition. In both cases the laboratory dissipator is fixed.
The independent plant rotation W is allowed in both versions of (L1).
Neither assumption gives permission to make W change for free under
the PC1432 total cap.

For the constant-factor extension of the variational path, removing
the normalized plant trace in a moving helper frame increases the
operator bound by at most a factor two. The proposed factor four is
safe. Left multiplication by a helper unitary preserves every
\(f_W\). The protected old joint space becomes a product with another
auxiliary subspace. The preparation can act in this product and use a
full Hermitian logarithm by charging its trace-free part and treating
the two local parts separately. Orthogonal flag copies protect arbitrary
input mixtures during the reversed path.

At a stopping time shorter than \(R/g\), faithfulness controls every
input eigenvector by the total final error divided by the smallest
Gibbs weight. The Hilbert–Schmidt square of the bad projection on the
initial product is \(\sum_i x_i=O_R(g^{-1})\). The projected anchors
therefore have uniformly \(O_R(g^{-1})\) jump cost at the end of the
backward path, also under all W. A stationary extension to R costs
\(o_R(1)\). This handles the different time quantifier of PC6974.
The cell-average propagator and the compressed exponential each
incur at most \(eh^2\) per cell for the relevant vectors, yielding (L3).

For (L4) the two orthogonal residual lines carry amplitudes
\(\cos^2u\, M_{10}\) and \(\sin u\cos u\,(M_{11}-M_{00})\), up to signs.
The untouched line receives \(M_{01}\). For \(x=p\) the bracket is
\(b-(b+d_-)p^2+4(b+d_-)p(1-p)\tan^2u\), proving (L5). The explicit
two-plane interaction has vanishing partial traces in both conventions.
The three-level version uses deterministic replacement. The six-level
version dispenses with it. The conclusion is a strict improvement and
a convergent approximation to the unrestricted finite-size infimum.
It does not identify an optimizer at a prescribed auxiliary size.

## 6. The critical number of copies

CRITICAL controls a terminal spectral quantile by a log determinant
on the full register. I checked (C5) by the no-gain propagator and
the ordered-eigenvalue inequality applied to
\(\rho^{1/2}W^*W\rho^{1/2}\). The sign in (C6) follows directly by
differentiating \(-d^{-n}\log\det\rho\). At fixed T independent
copies of a finite driven register prove superadditivity, with no
common norm cap inside (C1). Waiting at equilibrium gives monotonicity.
The pressure bound then gives the stated Lipschitz estimate.

In (C8) the target index of an entry with \(y_i-y_j>2t\) lies in
\(P_r\), for j in \(E_h\). Splitting at the first crossing gives a
compressed factor with \(y_i-y_j\ge t/r\). The number of possible
integers h is at most \(1+(y_i-y_j)/t\). The integrated multiplier
on that side is at most \((4r^2+8r)(y_i-y_j)^2\), and on the first
side is exactly the positive-part square. Controlling the opposite
sign through the adjoint of each twirling unitary uses the unital
algebra generated by jumps *without adjoining their adjoints*.
The commuting local trace projections give the variance bound.
The rank argument with \(b\) the upper half-fraction quantile uses
at least \(p_0/2\) of all eigenvalues even when rounding is needed.
For positive Z the reciprocal has derivative at least \(p_0/(2C_1)\).
This gives the \(O(\sqrt n)\) loss after choosing \(u=n^{-1/2}\)
at large n.

The matching construction fixes a block and its drive before taking
g large. Its simultaneous repetitions cost \(O(\log g)\) in operator
norm. Truncating their duration by \(L/g\) loses \(O(N/g)\) per group.
The two loading errors in §3 then give (C2)–(C4). The rate \(R(T)\)
is a regularized supremum unless separately evaluated. No statement
at the critical prefactor follows from (C4).

## 7. Prior scope and verification limits

The local #8998 text proves the qubit logarithmic order and a positive
floor, with certified approximations for fixed finite size. Its §1
leaves both the leading fast coefficient and the rate at fixed cap
open. The general jump formula and the sharp coefficient in the noisy
copy model are new relative to that document. The narrower cited
models use an ideal auxiliary (#6605), slow steady cooling (#6767),
a damped cold auxiliary (#8968), or a sustained objective (#8973).
The dilation argument has a precedent in #6767.

The December 25 scope note on #6605 credits a counterexample to the
proposed single pulse, giving \(3\pi b/16\) after pre-excitation. It
explicitly leaves the true optimum open. The equality to this number
under the total cap and the strict improvement with free local
rotations are compatible. The latter requires the frame changes to
be admissible while the dissipator stays fixed in the laboratory.

I did not run a large optimal-control search, test microscopic bath
models, or query external sources. The literature comparison is
limited to the local records above. It does not certify priority over
uncached publications or later discussions.
