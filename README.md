# Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points

**Mohammad Hajiaghayi and Danny Mittal** (University of Maryland, College Park)

📄 **[Read the paper (PDF)](explicit_lp_fixedpoints.pdf)** · Hexagon preprint [hexagon:2612.00833](https://hexagonmath.org/abs/2612.00833)

This repository holds the paper, its LaTeX source, and the exact-arithmetic
checkers that verify the numerical parameter certificates used in the proofs.

## Main results

OpenAI's November 2026 framework shows that fixed points of maximum-norm
contractions can be computed in polynomial time and that linear programming is
strongly polynomial, but it does not give the degrees of those polynomials.
This paper gives explicit bounds:

- **Maximum-norm contractions.** In dimension $d$, with gap at least $2^{-b}$
  and requested location error $2^{-k}$, let
  $L = 2 + b + k + \lceil \log_2(d+2) \rceil$. The external bit work, including
  oracle communication, is

  $$O\Big(\min\big\\{d^{26.159}L^{2.935},\ d^{26.322}L^{2.014}\big\\} + \min\big\\{d^{24.731}L^{3.605},\ d^{27.168}L^{3.001}\big\\}\Big)$$

  The map's own evaluation work is extra. For polylogarithmic $L$, the
  dimension exponent is $26.159$ up to logarithmic factors. For $L = \Theta(d)$,
  the total degree is $28.336$.

- **Linear programming.** For $m$ inequalities and $n$ variables:

  $$O\big((m+1)^{33.15} + (m+n+2)^{9}\big)$$

  charged operations in the arithmetic model. The output is an exact
  certificate of optimality, unboundedness, or infeasibility, and the rational
  numbers involved have polynomially bounded heights. Appendix E of the paper
  explains why the bound is stated in this model.

The paper also explains the polynomial consequences for simple stochastic,
mean-payoff and parity games, and for the related problems identified by
Soleymani and Farina.

The initial version (December 8, 2026) gave $d^{29.67}$ and total degree
$40.967$ for contractions and $(m+1)^{60.71}$ for linear programming. Its
certificates remain in `certificates/transport/` (see below).

## Repository layout

| Path | Contents |
| --- | --- |
| [`explicit_lp_fixedpoints.pdf`](explicit_lp_fixedpoints.pdf) | Compiled paper |
| [`paper/`](paper) | LaTeX source (`main.tex` plus section and appendix files) and bibliography |
| [`certificates/`](certificates) | Parameter data and exact-arithmetic checkers |

The checkers:

| File | What it checks |
| --- | --- |
| `certificates/lists/check.py` | The list rows of the recursive search (data in `lists/data`, `lists/policies`) |
| `certificates/ordered/check.py` | The ordered winner row of arity six |
| `certificates/signed_fp/check.py` | The signed rows for fixed points and their upper lines |
| `certificates/signed_fp4/check.py` | The signed row of arity four for fixed points |
| `certificates/signed_lp/check.py` | The signed row for linear programming; certifies the exponent $33.146$ before logarithmic factors |
| `certificates/schedule/fp_exponent.py` | The fixed-point width schedule and its exponents |
| `certificates/schedule/lp_exponent.py` | The linear-programming schedule; the exponent $33.146$ and the absorption of logarithmic factors below $33.15$ |
| `certificates/transport/envelopes/check.py` | The median rows, with outward-rounded interval arithmetic |
| `certificates/transport/check.py`, `suffix.py` | Certificates of the initial version (rows and schedules for $60.71$ and $29.67$) |

The paper's sections on exact verification and its appendices describe the
file formats and what each check establishes. These are exact arithmetic
checks, not formal proof verification.

## Reproducing the checks

The checkers need only Python 3 and its standard library. We tested them
with Python 3.15. From the repository root:

```sh
make verify      # checks of this version (about 40 s in total)
make verify-v1   # checks of the initial version (about 10 s)
```

`make verify` runs each checker in turn, for example
`python3 -I certificates/signed_lp/check.py`, which ends with

```
Total exponent before logs at most 33.146
```

and `python3 -I certificates/schedule/lp_exponent.py`, which ends with
`all checks passed`. A failed check raises an `AssertionError`.

## Building the paper

You need a TeX distribution with `pdflatex` and `latexmk`:

```sh
make pdf
```

This compiles `paper/main.tex` and copies the result to
`explicit_lp_fixedpoints.pdf`.

## Citation

```bibtex
@misc{hexagon:2612.00833v1,
  title={Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points},
  author={{Mohammad Hajiaghayi} and {Danny Mittal}},
  key={hexagon:2612.00833v1},
  howpublished={Hexagon preprint hexagon:2612.00833v1},
  year={2026},
  note={Contributor credit: Mohammad Hajiaghayi; Danny Mittal. Text origin: A mix of human-written and AI-generated. Some parts of this contribution, but not all, have been checked and understood by a human. Declared AI tools: OpenAI ChatGPT GPT-6.2 Astra; OpenAI Codex; Anthropic Claude Code Claude Opus 5.5},
  url={https://hexagonmath.org/2612.00833v1}
}
```

This is the entry generated by Hexagon ([BibTeX](https://hexagonmath.org/api/bibtex/2612.00833)).

## AI assistance

The paper's "Disclosure of AI assistance" section describes how AI tools were
used in preparing the manuscript and the checkers.

## License

- The paper (the text, the LaTeX source in `paper/`, and the PDF) is licensed
  under [CC BY 4.0](paper/LICENSE).
- The code and data in `certificates/` are licensed under the [MIT License](LICENSE).
