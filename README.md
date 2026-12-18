# Arbitrary closed cluster sets for log determinants on cofinal chains in Baumslag's metabelian group

**Shiwei Chen** | Nanjing Tech University, Nanjing 211816, China

[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) | [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)

[Read the paper](main.pdf) | [TeX source](main.tex) | [Exact checks](verify_certificates.py) | [Citation](CITATION.cff) | [DOI 10.5281/zenodo.25395539](https://doi.org/10.5281/zenodo.25395539) | [GitHub](https://github.com/shiwei-math/metabelian-luck-determinant-cofinal)

## Theorem A

Fix Baumslag's finitely presented, torsion-free, residually finite metabelian group

$$
G=\mathbb Z[X,X^{-1},(1+X)^{-1}]_{\rm add}\rtimes\mathbb Z^2,
\qquad A=1-2t(1-a).
$$

The generators of the second factor act by multiplication by $X$ and $1+X$.
Here $t$ is the first generator and $a$ is the additive element $1$.

After prescribing **any finite quotient** $G/K$, one can realize **every
nonempty closed subset** of $[0,\log 2]$ as the exact set of subsequential limits of

$$
\frac{\log|\det A_{G/K_i}|}{[G:K_i]}
$$

on a strictly descending cofinal normal chain inside $K$. The group and the
three-term element stay fixed. The infinite operator is injective, has log
Fuglede-Kadison determinant $\log 2$ and a positive Novikov-Shubin invariant.
Every finite regular matrix is invertible over the rationals. For the target
$\{0\}$ the normalized log determinants tend to zero.

A residual chain has trivial intersection. A cofinal chain eventually refines
each finite quotient. [Kammeyer, Theorem 2](https://arxiv.org/pdf/2609.15567v1#page=2)
gave the first counterexample to determinant approximation on ordinary
residual chains. His Heisenberg example converges on the cofinal net.

## Other results in the paper

- **Corollary B** gives a connected nonexpansive principal action of entropy
  $\log 2$ with the same possible cluster sets for normalized log counts of
  exact fixed points.
- **Corollary C** realizes those sets on the same towers for normalized log
  torsion in $H_4$ of covers of one closed orientable PL 12-manifold.
  No contractibility of the universal cover is asserted. The paper does
  not compute alternating torsion or refute the arithmetic
  [Bergeron-Venkatesh Conjecture 1.3](https://arxiv.org/pdf/1004.1083v1#page=2).
- **Theorem D** estimates the determinant defect on arbitrary finite Heisenberg
  quotients for two integral Laurent layers of unequal Mahler measure. It
  includes the error for simultaneous zeros. Corollary 5.2 controls the
  logarithms on the complementary orbits. Section 6 discusses the
  odd-prime formula and credits [Boschheidgen](https://arxiv.org/abs/2210.15240),
  [Ferudun](https://eulersolve.org/papers/aim-geometric-group-theory-0134/)
  and [Guo et al., EPOCH Appendix J.5](https://arxiv.org/pdf/2610.06986v2#page=40),
  including the latter's discussion of follow-up work.

## Reproduce the finite checks

Run from this directory with Python 3.10 or newer. Only the standard library
is used. All calculations use integers, rational numbers or exact finite
rings, including cyclotomic polynomial quotients.

```sh
python -B verify_certificates.py
python -O verify_certificates.py
python -B verify_certificates.py --mutate
python -B verify_certificates.py --unknown
```

| Mode | Expected exit | Expected result |
| --- | ---: | --- |
| `-B` | 0 | All ten checks pass |
| `-O` | 1 | Execution stops because assertions are disabled |
| `--mutate` | 1 | A changed character gives a different value from the direct integer determinant |
| `--unknown` | 2 | Invalid arguments produce usage text |

The checks include a refinement onto a group of order 72 with a relation
between the two shifts. They compare cyclic products with integer matrices
and return counts, test a block determinant strictly between $1/10$ and
$1/5$, count hits for 240 central twists and check a singular Gram matrix.
For Example 3.2 the determinant is $1025^3$ on the subgroup of order 48
and $1025^{18}$ on the quotient of order 288. The finite tests supplement
the mathematical proofs. They do not certify limits or the quantifier
over all finite quotients.

## Build and integrity

Compile the self-contained TeX source with Tectonic.

```sh
tectonic main.tex
```

The bibliography is included in the source. The PDF records the preprint
date of December 19, 2026. The disclosure of generative AI assistance
appears before the references.

[SHA256SUMS.txt](SHA256SUMS.txt) covers every tracked file except the manifest
itself. To check the original files before rebuilding, run the following
command in a shell with GNU coreutils, including Git Bash.

```sh
sha256sum -c SHA256SUMS.txt
```

A local rebuild can change PDF metadata and hence the digest.

## License

[MIT](LICENSE) | Copyright (c) 2026 Shiwei Chen.
