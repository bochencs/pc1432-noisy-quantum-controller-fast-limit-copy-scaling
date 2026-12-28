# A tensorized binary entropy bound for qubit registers

Use normalized traces \(\operatorname{tr}_n=2^{-n}\operatorname{Tr}\) and the associated norms \(\|X\|_2^2=\operatorname{tr}_n X^*X\). For \(B\ge0\) put
\[
 \operatorname{Ent}(B)=\operatorname{tr}_n(B\log B)
             -(\operatorname{tr}_n B)\log(\operatorname{tr}_n B).
\]
Let \(E_i\) be the trace-preserving conditional expectation deleting site \(i\), then tensoring with its identity. For \(X\ne0\) set
\(v_i(X)=\|X-E_i X\|_2^2/\|X\|_2^2\).
Define, with binary entropy \(h\) in nats,
\[
 f(v)=
 \begin{cases}
 \log2-h(1/2-\sqrt{v(1-v)}),&0\le v\le 1/2,\\
 \log2,&1/2\le v\le 1 .
 \end{cases}
\]
Then for every matrix on \(n\) qubits
\[
   \frac{\operatorname{Ent}(X^*X)}{\|X\|_2^2}
        \le\sum_{i=1}^n f(v_i(X))
        \le n f\left(\frac1n\sum_{i=1}^n v_i(X)\right).        \tag{E1}
\]
Product positive matrices attain the first bound. Identical positive factors attain both. In particular if \(\mu\) has ordinary trace one and von Neumann entropy \(nh(q)\), \(0\le q\le 1/2\), then
\[
              \sum_i v_i(\sqrt{\mu})
                      \ge \frac n2(1-2\sqrt{q(1-q)}).          \tag{E2}
\]
We include a direct proof. The key ingredient is the entropy version of two-by-two block norm compression.

## 1. Block compression

Let \(X=\begin{pmatrix}A&C\\ C^*&B\end{pmatrix}\ge0\) have blocks of size \(m\). The scalar matrix \(\widehat X=(\|X_{ij}\|_{2,m})_{i,j=1}^2\) uses **normalized** block Hilbert–Schmidt norms. Here \(\|D\|_{2,m}^2=\operatorname{Tr}(D^*D)/m\). It is positive semidefinite. For instance diagonalize \(C\) by independent left and right unitaries. If \(s_i\) are its singular values and \(a_i,b_i\) the resulting diagonal entries of \(A,B\), then \(s_i^2\le a_i b_i\). Sum and apply Cauchy–Schwarz. We claim
\[
 \operatorname{Ent}(X^2)\le
  \operatorname{Ent}(\widehat X^2)+
  \frac12\sum_{i,j=1}^2 \operatorname{Ent}(X_{ij}^*X_{ij}),       \tag{E3}
\]
each entropy using its own dimension.

For this paragraph use ordinary traces. Set \(g(u)=u^2\log u\) with \(g(0)=0\), and
\[
 \Delta(A,B,C)=\operatorname{Tr}g(X)-\operatorname{Tr}g(A)-\operatorname{Tr}g(B).
\]
For fixed \(C\) this is jointly concave in the two diagonal blocks. To prove it, for \(t>0\) consider
\[
 H_t=\log\det(X+tI)-\log\det(A+tI)-\log\det(B+tI).
\]
At each base point, by block-diagonal congruence and singular value decomposition reduce the diagonal blocks of \(X+tI\) to identities and the cross block to \(\operatorname{diag}(s_i')\), with \(0\le s_i'<1\). This changes neither \(H_t\) nor its directional derivatives if the same fixed congruence is applied along the direction. For variations \(U,V\) of the new diagonal blocks, minus the second derivative of the first log determinant is
\[
 \sum_{ij}
 \frac{|U_{ij}|^2+|V_{ij}|^2+2s_i's_j'\operatorname{Re}(U_{ij}\overline{V_{ij}})}
 {(1-(s_i')^2)(1-(s_j')^2)}
 \ \ge\ \sum_{ij}(|U_{ij}|^2+|V_{ij}|^2).
\]
Indeed \(1-s_i's_j'\ge (1-(s_i')^2)(1-(s_j')^2)\). This proves concavity of \(H_t\).

Apply \(\log u=\int_0^\infty[(1+t)^{-1}-(u+t)^{-1}]\,dt\) and divide \(u^2\) by \(u+t\). With \(S^2=\operatorname{Tr} C^*C\), integration by parts yields
\[
 \Delta=\lim_{R\to\infty}
 \left[2S^2\log(1+R)-R^2H_R+2\int_0^R t H_t\,dt\right].     \tag{E4}
\]
At zero \(t^2H_t\to0\) also for singular blocks. At infinity \(R^2H_R\to-S^2\) by the first two terms of the log determinant expansion. Thus \(\Delta\) is a pointwise limit of concave functions after replacing the boundary term by its constant limit. In the scalar case \(\Delta(a,b,1)\) is also increasing in either argument by \(H_t=\log(1-1/((a+t)(b+t)))\).

Return to the singular basis of \(C\). Average \(A,B\) by simultaneous diagonal signs, keeping \(C\) fixed. Concavity and unitary invariance give
\[
 \Delta(A,B,C)\le\sum_i\Delta(a_i,b_i,s_i).
\]
If \(S=0\) the assertion is immediate. Otherwise, for \(s_i>0\),
\(\Delta(a_i,b_i,s_i)=s_i^2\Delta(a_i/s_i,b_i/s_i,1)+2s_i^2\log s_i\).
A zero singular value contributes zero. Use Jensen with weights \(s_i^2/S^2\), then the increasing property and Cauchy–Schwarz. With \(A_2=(\operatorname{Tr}A^2)^{1/2}\) and \(B_2\) defined likewise, this gives
\[
 \Delta(A,B,C)-2\operatorname{Tr}g(|C|)
       \le S^2\Delta(A_2/S,B_2/S,1)
       =\Delta(A_2,B_2,S)-2g(S).
\]
Divide by \(m\) and use homogeneity of the last difference of degree two. Expanding the normalized entropies shows this is (E3).

## 2. Induction

The profile \(f\) is increasing and concave up to its constant part. For \(0<v<1/2\) put \(u=2\sqrt{v(1-v)}\). Then \(f'(v)=2\sqrt{1-u^2}\operatorname{arctanh}(u)/u\) decreases from \(2\) to \(0\). Its derivative with respect to \(u\) has the sign of \(u-\operatorname{arctanh}(u)\). For a positive two-by-two matrix \(A\) its two eigenvalues give the exact identity \(\operatorname{Ent}(A^2)=\|A\|_2^2 f(v_1(A))\).

At any fixed size, the bound for positive matrices implies it for all matrices. For each unitary \(U\), polar decomposition \(X=V|X|\) and Hilbert–Schmidt Cauchy–Schwarz give
\[
 2\operatorname{Re}\operatorname{tr}_n X^* U X U^*
   \le \operatorname{tr}_n |X|U|X|U^*
            +\operatorname{tr}_n |X^*|U|X^*|U^* .
\]
Use the two factors \(|X|^{1/2}V^*UV|X|^{1/2}\) and \(|X|^{1/2}U|X|^{1/2}\) in the inner product. Twirling on site \(i\) gives
\(\tfrac12(v_i(|X|)+v_i(|X^*|))\le v_i(X)\).
The two positive matrices have the same spectrum. Apply the positive bound twice and use concavity and monotonicity.

Now let \(X\ge0\) have \(n\) sites, grouped by the first qubit. We have
\(\|\widehat X\|_2=\|X\|_2\) and
\(\|E_1 X\|_2=\|(A+B)/2\|_{2,m}\le (\|A\|_{2,m}+\|B\|_{2,m})/2=\|E_1\widehat X\|_2\).
This bounds the first term of (E3) by \(\|X\|_2^2 f(v_1(X))\). For the remaining terms use induction on the blocks, which need not be positive. The weights \(\|X_{ij}\|_{2,m}^2/(2\|X\|_2^2)\) sum to one. For each site \(l>1\) their weighted average of \(v_l(X_{ij})\) equals \(v_l(X)\), since the conditional expectation acts blockwise. Omit zero blocks. Jensen and (E3) give the first part of (E1). The second is another application of Jensen. This proves (E1) and hence (E2).
