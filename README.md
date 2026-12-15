# Semifields from a trace restriction on skew polynomials

Research draft dated 15 December 2026 UTC. Jitendra Prajapati directed the project. OpenAI Codex generated the mathematics, manuscript and computational checks. No external referee review is asserted.

Read [the paper](trace-lift.pdf) or build [the source](trace-lift.tex). All TeX inputs and finite checks are included. No earlier draft or data download is needed.

## Main claims

* For every prime power q and s ≥ 2 the trace restriction gives semifields of order q^(6s), with center of order q and nuclei of orders q, q, q^(2s). The same quotient gives nested MRD codes of distances three and two over the field of order q^(2s). The construction, nesting and duality also work at s = 1.
* The parameter classification gives a closed orbit formula and autotopism orders. Each Knuth orbit has six isotopy classes, including all tensor permutations. There are two such orbits at order 4096 with q = s = 2.
* The six BEL-ranks are 3, 3, 3, 3, b, b. For s = 3t, 3t+1, 3t+2 the respective values of b are 8t+1, 8t+4, 8t+6. The ratio of largest to smallest is unbounded even with q fixed.
* Sections 13–16 state the comparison hypotheses. They include arbitrary admissible families in [Kölsch's two constructions](https://arxiv.org/abs/2405.09068), additive twists involving every coefficient of a cyclic model, and the two tables of [Longobardi, Marino, Santonastaso and Vinçotte](https://arxiv.org/abs/2612.15826v1). The comparisons concern specified constructions and equivalences. They do not establish absolute priority or exhaust all possible semifield families.

## Arithmetic replay

Run in this directory with Python 3.10 or later, a C++17 compiler named c++, and ordinary POSIX shell tools. Python uses only the standard library. All computational commands run with reduced scheduling priority.

```sh
shasum -a 256 -c SHA256SUMS
sh replay.sh
```

The first command checks the distributed files. On systems with GNU coreutils one can use `sha256sum -c SHA256SUMS`. The second command regenerates all five arithmetic logs under `build/` and compares them against the reference outputs. The full C++ replay includes hundreds of millions of rank tests. For a shorter C++ smoke test run `sh verify.sh --quick`. It deliberately changes the coverage and output.

| Tool | Scope |
| --- | --- |
| [count_orbits.py](count_orbits.py) | Integer formulas from Section 9. The call `python3 -B count_orbits.py 2 1 6` takes p, e, s and returns 374 for q = 2. |
| [example4096.py](example4096.py) | Both explicit binary tensors, all nonzero ranks, three pair dimensions, center, symmetry systems and restricted transport counts after recovering the two multiplication fields. |
| [binary_bel.py](binary_bel.py) | Both numerical certificates from Section 12. Converts between trace evaluations and coefficients in the stated bases, then contracts the full binary tensors for ranks 3, 3, 6. |
| [bel_certificates.py](bel_certificates.py) | Thirty further examples with both generators. Uses seeded trial choices and exact field arithmetic to check all split matrices and the output basis. |
| [verify.cpp](verify.cpp) | Separate field and matrix model. Checks spans, duality and idealizers, enumerates parameter actions in six cases and checks normalizer counts in four. Each rank tally is explicitly labeled exhaustive or sample in [verified.log](verified.log). |

A count of codewords for one parameter choice does not enumerate all parameter choices. The normalizer computations use proved structural restrictions and do not iterate over all invertible prime-field matrices. The proofs of the general theorems are in the manuscript. The two binary contraction certificates are the only explicit numerical instances used in the BEL-rank proof.

## Rebuilding the paper

Install a TeX distribution providing pdfLaTeX, Latin Modern, AMS packages, booktabs, enumitem, microtype, fancyhdr, geometry, xcolor and hyperref, together with Poppler's pdftotext. Run `sh build.sh`. The script sets a fixed timestamp, compiles three times, rejects remaining TeX warnings and box diagnostics, and writes the PDF and a page-by-page text check. TeX distribution versions can affect the PDF bytes.
