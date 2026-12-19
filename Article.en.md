# Exact Packing of Multiplicative Triples, Finite Tiling, and Prime-Field Density

## Abstract

We study packings by multiplicative translates of a fixed shape in prime fields and by translates in finite groups. For triples we give a fixed-dimensional exact formula and a constructive attainment theorem for every finite two-generator component. For the shape {1,2,3}, we obtain a limiting packing ratio of 1/3, explicit finite upper bounds, and a sharper pointwise bound on the deficit. We also obtain exact transfer and counting formulas, results for rectangular shapes, and rational natural density for primes admitting perfect packings of any fixed rational shape. The mean deficit for fixed multipliers 2 and 3 satisfies unconditional upper and lower bounds; its conjectured optimal exponent remains open. Random multipliers satisfy the conjectured order in a different, precisely specified model.

**Worked example.** Modulo 7, multiplying \(\{1,2,3\}\) by 1 and 6 gives disjoint triples covering all six nonzero residues. The counting bound therefore gives \(M(7)=2\).

## Main results

### 1. The packing problem and finite bounds

For prime $q>3$, let $M(q)$ be the largest number of disjoint translates $\{x,2x,3x\}$ among the nonzero residues. Then $M(q)/(q-1)\to 1/3$. For $q>81$ the ratio is at least $(1-4/\log_3 q)^2/3$. The article also gives a finite upper bound from the shortest admissible triangle-chain reaching a conflict, with a perfect-packing criterion when no such chain exists.

[Result in the English PDF](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=1).

#### Proof and scope

The upper bound starts with counting. The lower bound builds a three-color class in a cut fundamental cell, with no wrap-around collisions. Triangle-occupancy differences along a chain yield the finite upper bound.

### 2. A universal exact formula and construction

For every finite two-generator quotient with distinct shape elements, the maximum packing size is $(N-h)/3$, where $h$ is the six-form minimum in the article. The finite answer is exact; the construction attains the optimum. For prime-field triple packings multiply the component answer by its coset count.

[Result in the English PDF](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=2).

#### Proof and scope

Empty-triangle contours give signed intersection identities for three matchings. A signed contraction and a path-coloring construction show that feasible arithmetic data give an actual packing. The polynomial bit-complexity statement assumes the lattice data are supplied.

### 3. Other finite theorems

Twisted transfer traces compute the complete packing polynomial. CRT separates strata for composite moduli, including nonunit multipliers. Subgroup inversion and orbit counting give exact symmetry counts. Fixed strip families have an effectively computable eventual affine period.

[Result in the English PDF](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=2).

#### Proof and scope

Transfer-matrix states store compatibility across neighboring rows. Exact winding and seam repairs give additional formulas in their stated regimes; a shared period is not asserted for changing strip types.

### 4. General shapes and perfect prime fields

For a fixed rational shape with positive ratios, the large-prime packing ratio is the translation-packing density in its intrinsic exponent lattice. Perfect tiling of a finite field is a different event. For $\{1,2,3\}$ the natural density of perfectly tiled prime fields is $3/26$; for any fixed rational shape the density is rational after excluding finitely many bad reductions. The article gives an exact indexed-rectangle criterion in cyclic groups.

[Result in the English PDF](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=3).

#### Proof and scope

The packing limit comes from comparing finite quotients with lattice boxes. For perfect tilings, primary projection and compressed valuation types lead to a finite test. The rectangular criterion requires unique labelled representation.

### 5. Convergence, pointwise and on average

For $\Delta(q)=1/3-M(q)/(q-1)$, the effective upper bound is $(3+2\sqrt 3)\log(3)/(9\log q)$, with stronger asymptotic upper coefficient $\log(3)/3$. For fixed multipliers 2 and 3, the optimal mean exponent remains open. A different random-multiplier model has a proven mean order $N^{-1/2}$.

[Result in the English PDF](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=4).

#### Proof and scope

The marked lattice and its short relations control the deficit pointwise. The fixed-multiplier mean reduces to a weighted prime-divisor count in a specified middle range; finite census data do not settle it.

## Scope

The manuscript gives exact finite values, limiting density and finite counting results. The fixed-multiplier mean exponent remains open.

## Proof materials

[Proof Supplement I](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=6) · [Proof Supplement II](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=50).

## Keywords

splitter sets, packing sets, multiplicative translates, finite fields, triangular lattices, finite group tilings, lattice quotients, independence number, transfer matrices, Burnside orbit counting, prime-field density, Chebotarev density theorem, fixed-dimensional integer programming.

MSC2020: 05B40 (primary); 05C69, 11T71 (secondary).
