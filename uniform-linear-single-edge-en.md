# A uniform linear range for McKay's subset-moment problem

**Theorem.** For all integers \(k\ge2\) and \(n\ge9k\), assign arbitrary real weights \(w_e\) to the edges of \(K_n\). Let \(y_T=\sum_{e\subseteq T}w_e\) for every \(k\)-set \(T\), \(Y=\sum_Ty_T^2\), \(Z=\sum_Ty_T^4\), and \(s=\binom{n-2}{k-2}\). Then
\[
                  Y^2\ge sZ .
\]
For \(Y>0\) equality holds exactly when one edge has nonzero weight. Such an edge attains \(Z/Y^2=1/s\). Thus in the indicated range a two-class maximizer is obtained with two distinguished vertices, weight 1 on the edge between them, and all other weights zero. The factor 9 is a sufficient uniform bound. By the known complement transfer, the same sharp value is obtained on \((n-k)\)-sets, with maximizing scores proportional to the indicator that the set avoids two specified vertices.

For \(k=2\) scores are the edge weights themselves and \(Y^2-Z=2\sum_{e<f}w_e^2w_f^2\). Thus for \(Y>0\) the original edge weighting has exactly one nonzero entry at equality. For \(k=3\) the conclusion follows from the sharp threshold 13. For \(4\le k\le7\) the respective thresholds \(21,29,37,45\) suffice. The rest of the proof treats all \(k\ge8\) simultaneously. [Triangle threshold](triple-threshold-en.md) · [Finite-size thresholds](single-edge-lifting-en.md)

## Five small matrices control every number of vertices

Write \(z_{\{e,f\}}=w_e w_f\) for unordered pairs of different edges. Each coordinate (a flag) is a wedge on three vertices or a matching on four. A symmetric vertex-invariant Gram kernel is specified by 28 entries \(q\) indexed by overlap patterns of flags. Use the encoding from the [thirteen-vertex certificate](triple-threshold-en.md). We next give a sufficient positivity test that has no ambient vertex parameter.

For \(r=0,\ldots,4\), a marked flag has \(r\) distinct named vertices \(1,\ldots,r\), all of which occur in that flag. The other vertices are anonymous. Up to flag automorphisms, the numbers of marked types are \(2,3,5,6,3\), respectively. For two such types \(a,b\) on the same \(r\) names and \(J\subseteq[r]\), let \(q(a,b;J)\) denote the kernel entry when the two concrete flags share exactly the marked vertices in \(J\); separate the remaining named vertices across the flags and give distinct labels to all anonymous vertices. Define
\[
 D_r(a,b)=\sum_{J\subseteq[r]}(-1)^{r-|J|}q(a,b;J).
\]
For any concrete flags \(p,q'\), Möbius inversion on their set of common vertices gives
\[
 Q_{p q'}=\sum_{S\subseteq V(p)\cap V(q')}D_{|S|}
          \bigl(\mathrm{type}(p,S),\mathrm{type}(q',S)\bigr).
\]
In this formula the vertices in \(S\) are given matching names in both flags, in increasing order. For each underlying \(S\), the contribution has the form \(U_S D_{|S|}U_S^\mathsf{T}\), where the row of \(U_S\) for \(p\) is the indicator of its marked type when \(S\subseteq V(p)\), and zero otherwise. Thus all five \(D_r\succeq0\) imply \(Q\succeq0\) on *every* finite ground set. If all five are positive definite, then \(Q\succ0\). Indeed, for any nonzero vector of flag coordinates, take a nonzero coordinate with maximal support size, and let \(S\) be its full support. Among flags with support \(S\), distinct flags have distinct fully marked types. The corresponding \(U_S^\mathsf{T}\) applied to the vector is nonzero.

## A bivariate certificate of bounded degree

Write \((a)_j=a(a-1)\cdots(a-j+1)\), \(\rho_j=(k-2)_j/(n-2)_j,\ 0\le j\le6\), and \(D=(n-2)_6(n-2)_2>0\). Consider the normalized quartic
\[
 P=D\bigl((Y/s)^2-Z/s\bigr).
\]
Four edge occurrences use \(u\le8\) vertices. Let their distinct orderings be \((e,f,g,l)\). The coefficient in \(P\) is
\[
 D\sum_{(e,f,g,l)}
 \left(\rho_{|e\cup f|-2}\rho_{|g\cup l|-2}-\rho_{u-2}\right).
\]
Indeed the fraction of blocks through a fixed edge that also contain a prescribed union of \(j+2\) vertices including that edge is \(\rho_j\). The two factors in each quadratic product use indices at most 2. The denominator \(D\) clears the product denominators as well as each single denominator with index at most 6. Each cleared coefficient is a polynomial of total degree at most 8 in \(n,k\).

Set \(x=k-8,\ y=n-9k\), two nonnegative integers. The [certificate](single-edge-linear-wedge.json) supplies 45 rational 28-entry Gram kernels \(Q_{ij}\), \(i,j\ge0,\ i+j\le8\). They satisfy the polynomial identity
\[
 P=\sum_{i+j\le8}\binom xi\binom yj z^\mathsf{T}Q_{ij}z .
\]
The [standard-library checker](verify_linear_wedge.py) tests every quartic coefficient at the 45 points \(x,y\ge0,\ x+y\le8\). Distinct monomials up to relabeling all occur among the 31465 four-edge multisets on eight labels. At each grid point the comparison uses exact rationals. Since the binomial products form a basis for bivariate polynomials of total degree at most 8 and evaluation on this triangular grid is invertible, those tests establish the identity for all \(x,y\).

For each of the 45 kernels the program constructs all five \(D_r\), verifies the overlap inversion entrywise, and checks positive semidefiniteness by rational symmetric elimination. A positive pivot gives the usual Schur complement. If no diagonal entry is positive, the remaining matrix must be zero, which is checked in full. In the constant term \(i=j=0\), all five blocks are strictly positive definite. For all other terms the five blocks are positive semidefinite. All binomial multipliers are nonnegative on integer \(x,y\), and the multiplier of the constant term is one. Hence \(P\ge0\); equality forces \(z=0\), i.e. every product of weights on two different edges vanishes. This finishes the proof including its equality condition.

## Verification and prior result

Place [the checker](verify_linear_wedge.py), [its shared combinatorial routines](verify_single_edge_lift.py), and [the 45 kernels](single-edge-linear-wedge.json) in one directory. Run `python verify_linear_wedge.py` with assertions enabled. The [recorded verification](linear-wedge-check.log) found 225 positive-semidefinite matrices and 816 positive elimination pivots. The calculation uses rational arithmetic and has no numerical optimization dependencies.

Jianxiang21's public note 904304 previously gave an explicit sufficient bound for each fixed \(k\): writing \(b=\binom{k}{2}\), it assumes \(\sqrt{(k-2)/(n-2)}\le 1/[64b(b+1)]\). The theorem above supplies one linear bound for all \(k\). The general question at intermediate densities remains open. [McKay's question](https://mathoverflow.net/questions/506044) · [Public research notes](https://lefttosolve.com/api/desk/board?problem=mo-506044)

