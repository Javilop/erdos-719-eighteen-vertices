# Packing tetrahedra on eighteen vertices

[Paper](paper.pdf) · [LaTeX source](paper.tex) · [Certificates](data) · [Integer checker](ci/check.py) · [Verification workflow](https://github.com/Javilop/erdos-719-eighteen-vertices/actions/workflows/verify.yml)

Let $h$ count the distinct triples in a family on eighteen points. A tetrahedron consists of all four triples on four points. Let $m$ be the maximum number of tetrahedra that can be chosen without repeating a triple. We prove

$$h-3m\le\mathrm{ex}_3(18,K_4^{(3)}).$$

This inequality proves the eighteen-point case in rank three of [Erdős Problem 719](https://www.erdosproblems.com/719). This is a partial result on the general problem.

## How to verify

Use Python 3.10 or later from the repository root. The programs use only the standard library.

~~~sh
python3 -B -O ci/check.py
python3 -B -O ci/identities.py
python3 -B -O ci/negative.py
~~~

- The [checker](ci/check.py) reads seven files of integer multipliers and recomputes every local minimum and strict inequality in the paper. It checks every labelled five-point pattern, then uses a separate enumeration for the six-point terms with 34 possible first-five patterns up to relabelling and 1,024 possible extensions each. See the [expected totals](counts.txt).
- The [identity tests](ci/identities.py) check the cyclic family, the Steiner system, the sampling weights and incidence counts on examples.
- The [negative controls](ci/negative.py) check all seven certificates unchanged and reject 71 deliberately corrupted inputs.
- The [workflow](.github/workflows/verify.yml) checks the file digests, runs the three programs and archives their output. These are arithmetic checks supporting the written proof.

## Cross-check on six points

Run `python3 -B ci/full.py` with a C++20 compiler to repeat the independent check of the six-point minima for the 16-, 17- and 18-active certificates. The [driver](ci/full.py) reads the published integer coefficients, bounds the absolute sums for signed 64-bit arithmetic and compiles the [enumerator](ci/six_full.cpp). It also checks that the program rejects a truncated input table.

The enumerator visits all 1,048,576 labelled six-point hypergraphs directly. Each bit marks a missing triple in lexicographic order, starting at the least significant bit. The output gives each minimum and a mask attaining it. This checks the six-point part of the certificate. The Python checker above verifies the full incidence calculation.

## Scope and dependencies

Section 3 counts, for each tetrahedron and each outside point, how many of the four faces extend to a tetrahedron at that point. Three extensions force a fourth. Choosing a pair of outside points produces a count visible on a six-set. Comparing this count with the face degrees relates the six-set scores to the packing bound.

The seven certificates correspond to the numbers of active points allowed by Section 2 in a smallest counterexample. These are the earlier results used in Sections 2 and 3.

- [Theorem 1 and the general sampling lemma in the seventeen-point article](https://github.com/Javilop/erdos-719-seventeen-vertices/blob/ed187f2bf4c99ca72d9026d00aef84598599d596/paper.pdf) give the bound after deleting a vertex and a packing from its link, and the weighted packing estimate using a Steiner quadruple system on sixteen points.
- [Theorem 1 on deleting ten triples](https://github.com/Javilop/erdos-719-twenty-one/blob/dcefb839b33b163effcc9dcff3b4b9c95b03f050/paper.pdf) supplies a maximum packing whose deletion leaves a pair cover of the required size. We use this result only for links with packing number at most ten.

The two cited papers have their own computational dependencies. The link argument builds on work by [C. Davis and contributors](https://github.com/1337isnot1337/solved-conjectures/blob/9a18b679ae4035ffba65a6470a998b47b4fe9e46/research/erdos-719-clique-decomposition/LINK-REDUCTION.md).

## Attribution and licensing

Javi Lopez used OpenAI Codex extensively in the research, proof development, coding, testing and writing. The paper, original exposition and data are [CC BY 4.0](LICENSE-DATA). The original verification code is [MIT](LICENSE). See the [source notes](THIRD-PARTY-NOTICES.md).
