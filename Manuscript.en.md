# Exact Packing of Multiplicative Triples, Finite Tiling, and Prime-Field Density

Timur Bakhodirkhodzhaev · [ORCID](https://orcid.org/0009-0009-0068-8582)

16 December 2026 · [DOI 10.5281/zenodo.25262790](https://doi.org/10.5281/zenodo.25262790)

## Abstract

We study packings by multiplicative translates of a fixed shape in prime fields and by translates in finite groups. For triples we give a fixed-dimensional exact formula and a constructive attainment theorem for every finite two-generator component. For the shape {1,2,3}, we obtain a limiting packing ratio of 1/3, explicit finite upper bounds, and a sharper pointwise bound on the deficit. We also obtain exact transfer and counting formulas, results for rectangular shapes, and rational natural density for primes admitting perfect packings of any fixed rational shape. The mean deficit for fixed multipliers 2 and 3 satisfies unconditional upper and lower bounds; its conjectured optimal exponent remains open. Random multipliers satisfy the conjectured order in a different, precisely specified model.

## 1. The packing problem, finite bounds, and V.4/V.5

For prime q>3, let M(q) be the largest size of a set B for which the sets {b,2b,3b}, b in B, are disjoint in the nonzero residues. Counting gives 3M(q) ≤ q−1. Set H=〈2,3〉, N=|H| and c=(q−1)/N. The conflicts are the ratios 2, 3 and 2/3 and their inverses. The graph splits into c isomorphic components. Each is the triangular lattice modulo Λ=ker((u,v)↦2^u3^v mod q).

**Asymptotic packing.** M(q)/(q−1)→1/3. In fact for q>81 the ratio is at least (1−4/log₃q)²/3. A nonzero relation gives a nonzero integer difference of two 2,3-products divisible by q, hence its Euclidean length is at least log₃q/√2. Shrink a fundamental Voronoi cell so that all retained interior points are more than √2 from its boundary. Averaging over translations gives at least the shrunken area in integer sites; quotient edges cannot wrap inside this subset. The largest of the three colors u−v mod 3 gives the stated construction. The same limit also follows from the torus coloring theorem of Gimbel, Kündgen, Li and Thomassen.

**Finite upper bound.** Write a,b for 2,3 in additive coordinates on H. Let D={±a,±b,±(a−b)} and T={±(a+b),±(2a−b),±(a−2b)}. If the shortest T-walk from 0 to D has length L, then M(q)≤c⌊LN/(3L+1)⌋. If no such walk exists, M(q)=(q−1)/3. For an independent set of size m, adjacent triangles have occupancy zero or one; comparing their occupancies bounds the sum of indicator differences under each T-step by 2(N−3m). Telescoping and disjointness at a conflict step give 2m≤2L(N−3m). In the no-walk case the T-generated subgroup has index three and its cosets give equality. These answer the two questions of Yuan et al. The finite estimate is in general only an upper bound; Section 2 gives the exact answer.

## 2. A universal exact formula and construction

Let H be any finite two-generator quotient with 0,a,b distinct, N=|H|, and Λ=ker((x,y)↦xa+yb). Let α be the maximum number of disjoint translates of {0,a,b}. Put h*=N−3α, f₀(x,y)=−x−y, f₁(x,y)=x, f₂(x,y)=y, and let j(l)∈{−1,0,1} represent l_y−l_x modulo 3.

**Exact theorem.** Over l,k∈Λ with l+k≡2N(1,1) modulo 3Λ, minimize the maximum of the following six numbers, one for each permutation p of {0,1,2} (using positions 1 and 2, with sign relative to the order 0,1,2):

    −f_{p(1)}(l) − f_{p(2)}(k) − sgn(p) j(l).

The minimum is h*. Thus α=(N−h*)/3, and for the original prime-field problem M(q)=cα. This is unconditional; no finite-table extrapolation or assumption that a unimodular triple already exists is involved.

**Proof structure.** Empty triangles form a bipartite trivalent contour graph; decomposing its edges into three perfect matchings yields displacement and signed intersection identities. Those identities determine six permutation counts. A signed-compatible centroid-preserving lattice contraction reduces any feasible triangle to determinant zero or absolute determinant one, using primitive-edge moves, a medial lattice point, or the exceptional normalized area-seven triangle, classified using Hurkens's planar flatness theorem. Conversely, balanced six-count certificates build three mod-3 paths. Their intersections cancel the color obstruction; a corner and bad-edge charge deletes at most h+2 vertices, so a color class has size at least (N−h)/3. Eliminating the count variables gives the six-form minimum. Full lemmas and case analysis: [contours](Proofs.md#contours), [intersection law](Proofs.md#intersections), [contraction and construction](Proofs.md#construction), [scalar elimination](Proofs.md#scalar).

**Algorithms.** The minimum is nine fixed-dimensional integer programs, giving polynomial bit complexity for the optimum value once lattice data are supplied. A separate Gauss-reduced-basis evaluator uses O(log N) arithmetic steps with component data supplied; this does not include discrete logarithms or expanding a witness of linear size. The former general defect-parameter and twisted-transfer methods are exact alternatives, not prerequisites for the short formula. See [reduced-basis proof and algorithm](Proofs.md#reduced-basis).

## 3. Other finite theorems: counting, composite moduli, and strips

* **Packing polynomial.** In any finite abelian group, the conflict graph is determined by the nonzero differences of the shape. Its independence polynomial is the component polynomial raised to the index. A twisted transfer trace computes the entire polynomial, hence both the maximum and the number attaining it. A CRT refinement works for composite moduli even when some multipliers are nonunits, after excluding inadmissible labels by the original product condition.
* **Symmetry.** Counting fixed packings on quotient or weighted orbit-block graphs, followed by subgroup inversion and Burnside, gives exact optimizer counts under scaling and, where applicable, inversion. These are counts under the specified actions, not a classification of all graph automorphisms.
* **Fixed strip families.** Normalized max-plus powers lie in a bounded integer range after a fixed prefix, hence repeat. Each fixed seam twist then has an exact eventually affine-periodic maximum, with a computable prefix. This is not a uniform period over changing prime-field lattices. See [explicit fixed-strip families](Proofs.md#finite-algebra).
* **Boundary repair and special exact laws.** The wrap conflicts of a restricted periodic line packing are disjoint paths in the stated primitive strip regime; minimum deletion is the sum of floor(path vertex count/2). Further twisted-row, seam, and interval-return results give exact costs or sufficient conditions in their own domains. The path theorem repairs a given cut packing; it does not assert that every global optimum arises from such a cut.

Full proofs: [transfer](Proofs.md#transfer), [polynomial, CRT, periodicity and symmetries](Proofs.md#finite-algebra), [rectangles and seam repair](Proofs.md#rectangle-and-seams), [interval return and exact strips](Proofs.md#strips-and-random), [thin tori](Proofs.md#thin-tori).

## 4. General shapes and perfect prime fields

**Ordinary packing density.** For difference avoidance and its lattice-quotient formulation, see [Candela, Chamizo and Córdoba](https://arxiv.org/abs/2408.09301v4). For a fixed finite set of distinct nonzero rationals whose ratios are positive, after excluding the finitely many primes with undefined, zero or coincident reductions, the large-prime packing limit is the corresponding translation-packing density in its intrinsic exponent lattice. Box maxima with and without a clearance strip give explicit two-sided approximation; full density is equivalent to tiling that lattice. For triples, free rank two gives packing ratio 1/3 by a three-coloring. In rank one the three forbidden distances reduce to u,v,u+v after primitive normalization; the Liu–Zhu distance theorem gives the exact ratio. The possible ratios for triples are 1/3 and t/(3t+1) for positive integers t.

**Perfect-prime density is a different quantity.** It measures how often the *entire* finite field can be packed, not how much of a typical field can be packed. For {1,2,3} it is 3/26. The order criterion is that the 3-adic valuations of ord(2) and ord(3) coincide and exceed that of ord(6). Kummer and Chebotarev give conditional probability (1−9^−t)/4 at v₃(q−1)=t≥1; the density is the weighted sum of these conditional probabilities with weights 3^−t, giving 3/26. For any fixed finite set of distinct nonzero rationals the set of perfect primes has rational natural density. The general derivation passes to primary parts, uses Sands divisor exclusion and finite valuation-type compression, then sums the resulting prime-density states. It does not assume unrestricted necessity of Coven–Meyerowitz T2.

**Rectangles.** For an indexed shape {ix+jy : 0≤i<r, 0≤j<s} in a finite cyclic group, put X=ord(x), Y=ord(y), L=Y/gcd(Y,X/r) when r divides X. A perfect tiling by the indexed rectangle means that all rs shape labels are distinct and every group element has exactly one shape-plus-translate representation. Such a tiling holds iff r divides X, s divides Y, and either gcd(r,L)=1 or s divides L/gcd(r,L). Quotienting by 〈rx〉 reduces a complement for the x-interval to a transversal; occupied y-runs have lengths divisible by s. Choosing a consecutive transversal proves the converse. For two distinct positive prime bases, the criterion gives explicit local factors and hence a rational prime density for arbitrary side lengths.

Proofs: [lattice limit and rank classification](Proofs.md#shape-limits), [prime size and defect laws](Proofs.md#defect-and-prime-cardinality), [prime-power cases](Proofs.md#prime-powers), [arbitrary cardinality](Proofs.md#finite-algebra), [rectangular criterion and local factors](Proofs.md#rectangle-and-seams). Classical tiling criteria and known perfect-case/counting corollaries are not claimed as new.

## 5. Convergence, pointwise and on average

Write Δ(q)=1/3−M(q)/(q−1). The six-form minimum differs by at most one from its homogeneous version, so Δ(q)=G/(3√N)+O(1/N), where G is the gauge of the scaled marked relation lattice. Good thin components admit an exact seam law; for a shortest bad relation with color residue oriented to 1, the leading cusp term for h* is N/K, with explicit rounding loss. This yields the effective bound Δ(q)≤((3+2√3)/9)log(3)/log(q). An S-unit gcd theorem of Corvaja–Zannier gives Δ(q)=1/(3K_min(q))+o(1/log q), where K_min is the minimum cusp functional over oriented bad relations (infinite in the perfect case); in particular limsup Δ(q)log q≤log(3)/3. No sharpness of that limsup is claimed.

**Two different mean statements.** For uniformly random distinct nonzero multipliers in the cyclic group of order N, the expected deficit has order N^−1/2. For the fixed pair 2,3 and primes in (X,2X], only Ω(X^−2/3) and O(X^−1/3) are proved. The conjectured Θ(X^−1/2) is equivalent to the weighted count of primes with bad short relations having the corresponding order, and the proof isolates the middle band where the estimate is missing. New primitive-direction and multiplicative-order estimates remove parts of that band but do not finish it.

Proofs: [random model](Proofs.md#strips-and-random), [rate stratification](Proofs.md#prime-mean), [cusp, pointwise estimates and precise prime-mean criterion](Proofs.md#cusp).

## 6. Evidence and release scope

The independent finite controls and the prime census use overlapping ranges and must not be added together. The distributional conjecture in Section 5 is not inferred from a finite fit. See the [explicit finite checks](#finite-checks) and [geometric proof](Proofs.md#cusp).

See the [proof companion](Proofs.md#construction) for the full constructive argument. The exact finite formula does not depend on exhaustive prime testing. The fixed-multiplier mean exponent remains open.

<a id="finite-checks"></a>

### Finite checks

The enclosed Python check uses a literal conflict graph of the translated triples and exhaustive branching. It tests the original field directly for q = 7, 13, 23, 37 and 43. These checks are illustrations and a cross-check on the reduction, not a proof over all primes.

## Related work

Yuan, Chen, Feng and Ge posed the asymptotic and finite questions addressed in Section 1. Ye et al. use a related Cayley-graph formulation, and Roche-Newton, Shkredov and Winterhof study packing sets for a wider range of multipliers. The torus coloring theorem gives an alternative route to the limit in Section 1. The rank-one infinite packing result uses known distance-graph results; Frankl, Kupavskii and Sagdeev give the exact one-dimensional three-point packing result used for the finite seam application. The finite six-form minimum in Section 2 is a separate statement: it gives the exact maximum on the quotient, not just an infinite-line ratio or a finite upper bound.

## References

- Yuan, Chen, Feng and Ge, [New Results on Limited Magnitude Error Correcting Codes](https://arxiv.org/abs/2607.05026v1), Problems V.4 and V.5.
- Roche-Newton, Shkredov and Winterhof, [Packing Sets](https://arxiv.org/abs/1611.00529v2).
- Frankl, Kupavskii and Sagdeev, [Solution to a conjecture of Schmidt and Tuller on one-dimensional packings and coverings](https://arxiv.org/abs/2203.03873v2).
- Ye, Zhang, Zhang and Ge, [Some New Results on Splitter Sets](https://arxiv.org/abs/1911.01722).
- Gimbel, Kündgen, Li and Thomassen, [Fractional Coloring Methods with Applications to Degenerate Graphs and Graphs on Surfaces](https://doi.org/10.1137/18M1177317).
- Liu and Zhu, [Fractional chromatic number and circular chromatic number for distance graphs with large clique size](https://doi.org/10.1002/jgt.20020).
- Hurkens, [Blowing up convex sets in the plane](https://doi.org/10.1016/0024-3795%2890%2990010-A).
- Lenstra, [Integer Programming with a Fixed Number of Variables](https://doi.org/10.1287/moor.8.4.538).
- Łaba and Londner, [Splitting for Integer Tilings](https://academic.oup.com/imrn/article/2025/8/rnaf090/8110886).
- Corvaja and Zannier, [A lower bound for the height of a rational function at S-unit points](https://arxiv.org/abs/math/0311030v2).

This work was carried out with substantial assistance from OpenAI's GPT models.

- Pablo Candela, Fernando Chamizo, and Antonio Córdoba, *On sets with missing differences in compact abelian groups* (2025). [arXiv](https://arxiv.org/abs/2408.09301v4).
