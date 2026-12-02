# Exact single-edge thresholds for nine infinite families of subset sums

Let \(w\) give a real weight to each edge of \(K_n\). For every \(k\)-set \(T\), put \(y_T=\sum_{e\subseteq T}w_e\), \(Y=\sum_T y_T^2\), \(Z=\sum_T y_T^4\), and write \(s_n=\binom{n-2}{k-2}\). A single nonzero edge gives \(Z/Y^2=1/s_n\).

**Theorem.** For each \(k\) in the table and every \(n\ge m_k\), the maximum of \(Z/Y^2\) over \(Y>0\) equals \(1/s_n\). Equality requires and is achieved by precisely one nonzero edge. For every \(k<n<m_k\), the maximum is strictly larger than \(1/s_n\). At the exceptional boundary \(n=k\), there is one sample, so the ratio equals 1 for every weighting with nonzero score.

| Subset size \(k\) | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First vertex count \(m_k\) | 21 | 29 | 37 | 45 | 54 | 62 | 70 | 78 | 86 |

For \(k=3\), the corresponding threshold is 13 and all the smaller optimal values are known. [Triangle threshold proof](triple-threshold-en.md)

## The finite lifting principle

The following reduction applies to *any* fixed subset size \(k\). Fix \(m\ge2k\). On \(m\) vertices let \(Z_m=\sum_T y_T^4\) and, for \(1\le d\le k\), let
\[
 H_d=\sum_{\substack{|T|=|U|=k\\|T\setminus U|=d}} y_T^2y_U^2 ,
\]
using ordered pairs. For an integer \(h\ge0\) define a quartic form on the same \(m\) vertices by
\[
 F(h)=\sum_{d=1}^k\frac{\binom{m-k+h}{d}}{\binom{m-k}{d}}H_d
        -\left(\binom{m+h-2}{k-2}-1\right)Z_m.
\]
On a graph with \(n=m+h\) vertices, choose a uniform \(m\)-subset \(B\). Then
\[
 \mathbb E_B F(h)(w|_B)=
       \frac{\binom m k}{\binom n k}\left(Y^2-s_n Z\right).
\]
Indeed the probability of containing \(T\) is \(\binom m k/\binom n k\). Conditional on containing \(T\), the probability of containing \(U\setminus T\), with \(|U\setminus T|=d\), is \(\binom{m-k}{d}/\binom{n-k}{d}\). These probabilities cancel the individual coefficients.

Expand the degree-\(k\) polynomial \(F(h)\) in its Newton basis:
\[
 F(h)=\sum_{r=0}^k\binom hr F_r,\qquad
 F_r=\sum_{j=0}^r(-1)^{r-j}\binom rj F(j).
\]
For \(r=k-1,k\) each \(F_r\) is nonnegative at all real edge weights: the negative term in \(F\) has degree \(k-2\), while the binomial coefficients of each \(H_d\) in the Newton expansion are \(\binom{m-k}{d-r}/\binom{m-k}{d}\ge0\). It therefore suffices to prove nonnegativity of the \(k-1\) quartics \(F_0,\ldots,F_{k-2}\) on \(m\) vertices once. If \(F_0\) vanishes only on weights having at most one nonzero edge, then the propagated inequality has the same equality condition. Indeed equality makes \(F_0(w|_B)=0\) on every \(m\)-set, and every two edges lie in some such set.

## Exact finite certificates

For each row, take \(m=m_k\). In the squarefree quadratic coordinates \(z_{\{e,f\}}=w_e w_f\) for \(e\ne f\), the [certificate](single-edge-lift-certificates.json) gives rational matrices
\[
 F_r=z^\mathsf{T}Q_r z,\qquad Q_r\succ0,\qquad 0\le r\le k-2.
\]
Each matrix has 28 independent entries under vertex permutations, with the encoding specified in the [triangle threshold proof](triple-threshold-en.md). Here are the checks that turn the supplied numbers into a proof.

Let a quartic monomial use \(u\) vertices. Its coefficient \(P_n\) in \(Y^2-s_nZ\) is computed by listing its distinct ordered edge arrangements \((e,f,g,l)\). Sum \(\binom{n-i}{k-i}\binom{n-j}{k-j}\), where \(i=|e\cup f|\) and \(j=|g\cup l|\) count vertices. Subtract \(s_n\binom{n-u}{k-u}\) once for each arrangement. A binomial with invalid lower index counts as zero. By the expectation identity, its coefficient in \(F(h)\) equals
\[
 P_n\frac{\binom m k}{\binom n k}\frac{(n)_u}{(m)_u},
 \qquad (x)_u=x(x-1)\cdots(x-u+1).
\]
This identity can also be obtained by comparing coefficients under the uniform restriction, since the monomial survives with probability \((m)_u/(n)_u\). Taking the integer finite difference gives the coefficient in \(F_r\). The standard-library [checker](verify_single_edge_lift.py) compares this with the coefficient from the Gram matrix for all 31465 four-edge multisets on eight labels, which cover all monomials up to vertex relabeling.

For positive definiteness, fix four vertices pointwise and permute the other \(m-4\). The 71 orbit indicators of edge pairs span its fixed subspace. For representatives \(p\in I\), compute the compressed form \(B_{IJ}=|I|\sum_{q\in J}(Q_r)_{pq}\). The program counts placements of the vertices of \(q\): each vertex outside the fixed four either agrees with one of the external vertices already in \(p\), or takes a fresh label. If \(p\) has \(a\) external vertices and \(b\) fresh labels are required, there are \((m-4-a)_b\) injections. Division by the number of internal reorderings preserving the fixed pattern ensures each unordered pair of edges is counted once. The program also compares the entire counting procedure against direct enumeration at \(m=9\).

After clearing a positive denominator, exact Bareiss elimination verifies every leading principal minor is strictly positive. This proves positivity on the fixed subspace. Were an invariant matrix to have a nonpositive eigenspace, a coordinate vector would project nontrivially to it. Moving the at most four vertices of the coordinate inside the fixed set gives a nonzero vector in both the fixed subspace and the nonpositive eigenspace, a contradiction. Hence each full \(Q_r\) is positive definite. In particular \(F_0=0\) forces \(w_e w_f=0\) for all distinct \(e,f\).

For each smaller \(k<n<m_k\), the same data file supplies an integral weighting specified by a set size and the three within/crossing/outside weights. For a sample with \(j\) vertices in that set its score is \(\binom j2\theta_{\rm in}+j(k-j)\theta_{\rm cross}+\binom{k-j}2\theta_{\rm out}\) with multiplicity \(\binom aj\binom{n-a}{k-j}\). In each of the 401 cases direct integer arithmetic gives \(s_nZ>Y^2\).

## Complementary sizes and verification

When \(\ell=n-k\ge2\), complement duality transfers the optimal scores. For \(n\ge m_k\) the extremizing scores on \(\ell\)-sets are the nonzero multiples of the indicator that the set *avoids* two specified vertices. A single nonzero edge for the \(\ell\)-set problem itself gives the indicator that the set *contains* both vertices, whose ratio is \(1/\binom{n-2}{\ell-2}\). Thus the conclusion transferred by duality concerns score vectors. The integer tests for the smaller parameters include the near-boundary cases \(n=k+1,k+2\). [Complement formula and proof](triple-threshold-en.md)

Run `python verify_single_edge_lift.py` with Python 3 and assertions enabled in the directory containing the certificate. The [verification log](single-edge-lift-check.log) records 63 positive-definite Gram matrices and 4473 positive leading principal minors. The result proves global single-edge optimality and its exact onset in nine parameter families of McKay's problem. Jianxiang21 had previously proved global single-edge optimality for every fixed \(k\) under an explicit larger lower bound on \(n\) in note 904304; bobjones523 had determined the local-stability condition for a single edge in note 914229. The table concerns the global maximum. [Original question](https://mathoverflow.net/questions/506044) · [Public research notes](https://lefttosolve.com/api/desk/board?problem=mo-506044)

