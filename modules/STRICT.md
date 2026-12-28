# PC1432. The Gibbs compression exponent can be strictly improved

## 1. A two-temperature criterion for a single bath

Use the thermal qubit of #8998 and [CRITICAL](CRITICAL.md). Write \(a>b>0\) for the lowering and raising rates, \(\beta=\log(a/b)\), \(q_s=(1+e^s)^{-1}\), and \(h(u)=-u\log u-(1-u)\log(1-u)\). The equilibrium excitation is \(q_\beta\). The bath temperature and rates stay fixed throughout. The parameters \(s_j\) below only specify an ordering of strings.

Fix \(0<p<1\), put \(\theta=p\beta\), and define
\[
 t=\frac1{a+b}\log\frac{1/2-q_\beta}{q_\theta-q_\beta},
 \qquad
 F(s)=b(1-q_s)(e^{(1/p-1)s}-1)+a q_s(e^{-(1/p-1)s}-1).
 \tag{S1}
\]
Suppose there are \(s_1,s_2>0\) and weights \(\alpha_1,\alpha_2>0\) summing to one with
\[
 \sum_j\alpha_j h(q_{s_j})=h(q_\theta),\qquad
                    \sum_j\alpha_j F(s_j)<0 .                 \tag{S2}
\]
Then for every \(T>t\),
\[
                          R(T)>D(I/2\Vert\tau).                \tag{S3}
\]
In particular the threshold \(1/R(T)\) for the optimal fast-control coefficient is strictly smaller than \(1/D\). The strict example uses ordinary amplitude damping, with no auxiliary reset or additional reservoir.

For example take \(a=1,\ b=e^{-20},\ p=1/2,\ \theta=10\). Set \(s_1=\log 2\). Choose \(\alpha_1=\alpha>0\) small and choose \(s_2=s_2(\alpha)\) by the equality in (S2). This is possible since \(h(q_s)'=-s q_s(1-q_s)<0\) for positive \(s\). At \(\alpha=0\) the weighted sum of \(F\)'s is zero. Its derivative there is
\[
 F(\log 2)+\frac{2(1-e^{-20})}{10}
                   [h(1/3)-h(q_{10})]<0 .
\]
Indeed \(F(\log 2)=(4e^{-20}-1)/6\) and the bracket is less than \(\log 2<0.7\). This proves (S2) without an asymptotic temperature limit.

## 2. A moment pulled back through the bath

Let \(N(x)\) be the number of ones in an \(n\)-bit string. The diagonal state evolves as independent two-state chains in the absence of control. Under the product equilibrium law \(\lambda(x)=e^{-\beta N(x)}/(1+e^{-\beta})^n\), the terminal moment of \(e^{\beta N}\) is
\[
             M_0=\left(\frac{2}{1+e^{-\beta}}\right)^n .
\]
Weighting the terminal string by \(e^{\beta N}/M_0\) makes its law uniform. By detailed balance the earlier string a time \(t\) back is then distributed as the product of \(n\) Bernoulli variables with parameter \(q_\beta+(1/2-q_\beta)e^{-(a+b)t}=q_\theta\). Consequently the pulled-back moment
\(w(x)=\mathbb E_x e^{\beta N(X_t)}\) is a constant times \(e^{(\beta-\theta)N(x)}\) and
\[
                 \lambda(x)w(x)/M_0
                  =e^{-\theta N(x)}/(1+e^{-\theta})^n .
 \tag{S4}
\]

Insert a short additional operation before this final waiting period. At its start, apply a permutation \(\pi_n\) sending strings sorted by increasing \(N\) onto strings sorted by increasing energy
\[
 E_n(x)=\sum_{j=1}^2 s_j N_j(x),
\]
where \(N_j\) counts ones in group \(j\), of size \(n_j\) with \(n_1=\lfloor\alpha_1 n\rfloor,\ n_2=n-n_1\). Break ties in any fixed manner. Wait \(\delta\) under the bath and apply \(\pi_n^{-1}\). Use stationary waiting for any surplus time. For the moment allow zero pulse durations. Section 5 restores bounded drives.

Put \(m_n(x)=N(\pi_n^{-1}x)\) and let \(P_\delta\) be the free Markov kernel. By (S4) the new terminal moment divided by \(M_0\) is
\[
 \frac{M_\delta}{M_0}
      =\sum_x \nu_n(x)\mathbb E_x
              \exp\big((\beta-\theta)(m_n(X_\delta)-m_n(x))\big),
 \quad
 \nu_n(x)=\frac{e^{-\theta m_n(x)}}{(1+e^{-\theta})^n}.
 \tag{S5}
\]

## 3. Ranks and entropy

For group proportions \(v=(v_1,v_2)\in[0,1]^2\) write
\(e(v)=\sum\alpha_j s_j v_j\),
\(H(v)=\sum\alpha_j h(v_j)\), and \(\bar s=\sum\alpha_j s_j\).
For \(0\le u\le\bar s\) let
\[
 G(u)=\max_{e(v)=u}H(v),\qquad h(z(u))=G(u),
\]
taking \(z\le1/2\) on the lower half and \(z\ge1/2\) on the upper half. The maximizer is unique by strict concavity. For interior \(u\) it is \(v_j=q_{\xi s_j}\), where \(\xi\in\mathbb R\) is fixed by the energy. The map from \(\xi\) to energy is strictly decreasing with negative derivative. Thus \(G\) is continuous, increases to \(\log 2\) and then decreases. In the interior \(G'(u)=\xi\). The function \(z\) is continuous. At
\[
 v_j^*=q_{s_j},\qquad u_*=e(v^*),
\]
(S2) gives \(z(u_*)=q_\theta\). Since \(u_*<\bar s/2\), \(z\) is smooth near \(u_*\) with \(z'(u_*)=1/\theta\).

For \(v_j(x)=N_j(x)/n_j\), we have uniformly in \(x\)
\[
                      m_n(x)/n=z(e(v(x)))+o(1).                 \tag{S6}
\]
To see this take any subsequence with limiting \(v\). When \(0<e(v)<\bar s/2\), the exponential rate of the ascending rank in the \(E_n\) order is \(G(e(v))\). The at most \((n+1)^2\) types have sizes \(\exp(nH(v)+o(n))\) uniformly, by the binomial bounds. For the lower bound take types with strictly lower limiting energy tending to the maximizer. For the upper bound use the maximum up to the given energy. This includes every possible tie rank. Energy zero gives rate zero. In the upper half use the descending rank and complementation. At the midpoint both rank rates are \(\log 2\). The same rank computation for the \(N\)-order has rate \(h\) on each corresponding half. These facts force (S6) along the subsequence and compactness gives the uniform statement.

The \(\nu_n\)-probability of a type \(v\) in (S5) has normalized log
\[
 H(v)-\theta z(e(v))-\log(1+e^{-\theta})+o(1)\le o(1).
\]
The continuous main term vanishes only at \(v^*\). Indeed \(H(v)\le h(z(e(v)))\), with equality only at the entropy maximizer for that energy. The remaining one-variable expression is the negative binary relative entropy to \(q_\theta\). It vanishes only at \(z=q_\theta\). Thus every fixed neighborhood of \(v^*\) has exponentially small complement under \(\nu_n\).

## 4. A strict decrease in the exponential rate

We justify the sign in (S2) at fixed small \(\delta>0\), before sending \(n\) to infinity. In (S5) put
\(B_n=N_{\rm flip}\), the number of coordinates different between \(x\) and \(X_\delta\). Conditional on \(x\), these are independent mismatches, each of probability at most \(c\delta\) for a fixed \(c\).

Fix a small constant \(\eta>0\). For \(v(x)\) in a sufficiently small fixed neighborhood of \(v^*\) and \(B_n\le\zeta n\) with a sufficiently small fixed \(\zeta>0\), smoothness in §3 and (S6) imply
\[
 (\beta-\theta)(m_n(X_\delta)-m_n(x))
 \le (1/p-1)(E_n(X_\delta)-E_n(x))+\eta B_n+o(n).
 \tag{S7}
\]
The \(o(n)\) is uniform. In fact \(E_n/n-e(v)=O(1/n)\), and \(|E_n(X_\delta)-E_n(x)|\le (\max_j s_j)B_n\). The derivative error can thus be made as small as needed by continuity of \(z'\).

Without the cutoff on \(B_n\), the conditional expectation of the exponential of the two explicit terms on the right of (S7) factors. Its normalized log equals
\[
 \delta\sum_j\alpha_j\left[
 (1-v_j)b(e^{(1/p-1)s_j+\eta}-1)
 +v_j a(e^{-(1/p-1)s_j+\eta}-1)\right]+O(\delta^2+1/n).
\]
This follows from the one-bit probabilities \(b\delta+O(\delta^2)\) and \(a\delta+O(\delta^2)\) of a change. At \(v^*\) and \(\eta=0\) the coefficient is strictly negative by (S2). Take \(\eta\) small and restrict the neighborhood accordingly. This part of (S5) has strictly negative exponential rate for all sufficiently small fixed \(\delta\).

For completeness the excluded terms cannot change this sign. Outside the neighborhood let \(-c_1<0\) bound the limiting normalized log of its \(\nu_n\)-mass. Reduce \(\zeta>0\) further so that global uniform continuity of \(z\) and (S6) bound the left side of (S7) by \(c_1 n/2\) whenever \(B_n\le\zeta n\), for all large \(n\). This term has negative rate. For \(B_n>\zeta n\), its probability is at most \(2^n(c\delta)^{\zeta n}\) and the exponential weight is at most \(e^{(\beta-\theta)n}\). Reduce \(\delta\) once more, keeping \(\delta+t<T\). This proves
\[
                     \limsup_n \frac1n\log(M_\delta/M_0)<0.    \tag{S8}
\]

## 5. From a terminal moment to a finite driven register

Write \(\lambda_\delta\) for the new terminal diagonal law. Jensen's inequality under the uniform law \(U_n\) gives
\[
 \log M_\delta=\log\mathbb E_{U_n}[2^n\lambda_\delta(x)e^{\beta N(x)}]
        \ \ge -D(U_n\Vert\lambda_\delta)+\beta n/2.
\]
For \(M_0\) there is equality. Therefore (S8) gives a strict per-site gain in reverse relative entropy over equilibrium, already for some fixed finite \(n\).

Fix such an \(n\) before bounding the drive. Use the positive time surplus to implement each permutation by a Hermitian logarithm over a short nonzero interval, with proportionately large but finite norm. The bath remains on. At this fixed size the total trace-norm error tends to zero with pulse durations by Duhamel's formula. The ideal terminal state is positive definite, so the strict determinant inequality survives by continuity. These finite drives are admissible in (C1). This proves (S3). The construction from §5 of CRITICAL enforces the common cap \(g\) when this finite protocol is used in the cooling problem.
