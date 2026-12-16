# Exact triple-packing proof software

This Python 3.10+ standard-library implementation evaluates the exact finite result for the three-element shape. The underlying twelve research modules are preserved byte-for-byte; source-sha256.json identifies them. No prior optimum or census is read by the solver when called with --prime or --component.

From the extracted archive root:

    python proof-software/phase24-reduced-scalar.py --prime 43 --witness
    python proof-software/phase24-reduced-scalar.py --component 42 13 3
    python proof-software/replay_census.py --census Prime-census.json --literal-verifier verify_small_fields.py

For a component specify the cyclic order N and two distinct nonzero shifts a and b modulo N, with gcd(N,a,b)=1. The witness lists starting positions in one component; for prime-field runs, multiply the component maximum by the returned component_index, or use full_maximum directly. Generating a witness can take linear work and is optional. The logarithmic arithmetic-step statement applies to the solver given N,a,b, not to recovering the component from a bare prime. Do not invoke the legacy solver without an argument: its historical research replay is not the archive entry point.

The census replay recomputes prime coordinates and the exact optimum from scratch, comparing them with each archived answer. Five small prime cases also use a separate literal conflict-graph verifier and check that the constructive witness has disjoint translates. These checks cover finite results, not the asymptotic claims. Definitions and full mathematical arguments are in the article and its supplements.

The original Python software is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt); see [rights and attribution](LICENSING.md). Use the software entry in [citation.bib](citation.bib) to cite the evaluator, and the article entry when citing the mathematics.
