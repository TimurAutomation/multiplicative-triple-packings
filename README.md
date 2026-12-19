# Exact Packing of Multiplicative Triples, Finite Tiling, and Prime-Field Density

Timur Bakhodirkhodzhaev · [ORCID](https://orcid.org/0009-0009-0068-8582)

[DOI](https://doi.org/10.5281/zenodo.25332848)

[Full PDF](Multiplicative-Triple-Packings.pdf) · [Short PDF](Multiplicative-Triple-Packings-Short.pdf) · [Proof materials](Proof-materials.zip)

- [English article](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=1) ([TeX](Article.en.tex))
- [Proof Supplement I](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=6) ([TeX](Proof-Supplement-I.en.tex))
- [Proof Supplement II](https://timurautomation.github.io/mathematical-proofs/multiplicative-triple-packings/Multiplicative-Triple-Packings.pdf#page=50) ([TeX](Proof-Supplement-II.en.tex))
- [Manuscript text](Manuscript.en.md): exact formula, finite and asymptotic results, and bibliography.
- [Proof companion](Proofs.md): proofs and auxiliary results.
- [Prime census](Prime-census.json): 12,249 existing finite results, documentary data rather than evidence for the asymptotic mean.
- [Finite checks](verify_small_fields.py): Python 3.10+ and standard library only. Run python verify_small_fields.py.

Topics: splitter sets, finite group packings, group tilings, independence numbers, and prime-field densities.

- [Mathematical result reader](Article.en.md)
- [Publication metadata](Publication-metadata.json)

## Reproduce the results

- [Proof index: find the exact page in each supplement](Proof-Index.en.md).
- [Software and reproducibility instructions](SOFTWARE.md).
- The proof-materials archive includes both supplements, TeX, exact solver and finite data.

This work was carried out with substantial assistance from GPT-6.2.

Build requirements: use pdfLaTeX with the Latin Modern package for the article, and XeLaTeX with Latin Modern Roman for the proof supplements. Compile each twice to resolve cross-references.

## Licenses

The article and original research materials are [CC BY 4.0](LICENSE-CC-BY-4.0.txt). The original Python proof and verification code is [Apache-2.0](LICENSE-APACHE-2.0.txt). See the [file-by-file license scope](LICENSING.md).

Editorial update: the first five pages give the article; the full reading edition includes both numbered proof supplements and a linked contents list. The statements of the main results, finite census, and verification code are unchanged. Version 1.0.2 was a [GitHub-only release](https://github.com/TimurAutomation/multiplicative-triple-packings/releases/tag/v1.0.2). Its PDF points to the reserved DOI used for the archival version 1.0.3. The last earlier Zenodo version was [1.0.1](https://doi.org/10.5281/zenodo.25326453).

The article and both proof supplements are available in the separately distributed Multiplicative-Triple-Packings.pdf. This archive retains the manuscript and proof TeX, verification code, data, and licenses. The original component sources are the inputs to the full reading edition.
