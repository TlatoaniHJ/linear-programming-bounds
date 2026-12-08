# Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points

**Mohammad Hajiaghayi and Danny Mittal** (University of Maryland, College Park)

📄 **[Read the paper (PDF)](explicit_lp_fixedpoints.pdf)**

This repository holds the paper, its LaTeX source, and the exact-arithmetic
checkers that verify the numerical parameter certificates used in the proofs.

## Main results

OpenAI's November 2026 framework shows that linear programming is strongly
polynomial and that fixed points of maximum-norm contractions can be computed
in polynomial time, but it does not give the degrees of those polynomials. A
direct accounting with OpenAI's original parameters gives a linear-programming
bound of degree in the hundreds. This paper gives explicit bounds:

- **Linear programming.** For $m$ inequalities and $n$ variables:

  $$O\big((m+1)^{60.71} + (m+n+2)^{9}\big)$$

  charged operations. The output is an exact certificate of optimality,
  unboundedness, or infeasibility, and the rational numbers involved have
  polynomially bounded heights.

- **Maximum-norm contractions.** In dimension $d$, with gap at least $2^{-b}$
  and requested location error $2^{-k}$, let
  $L = 2 + b + k + \lceil \log_2(d+2) \rceil$. The external bit work, including
  oracle communication, is

  $$O\Big(\min\big\\{\, d^{29.67} L^{27.88},\ L\,(d+L)^{39.967} \,\big\\}\Big)$$

  The map's own evaluation work is extra. For polylogarithmic $L$, the
  dimension exponent is $29.67$ up to logarithmic factors. For $L = \Theta(d)$,
  the total degree is $40.967$.

The paper also explains the polynomial consequences for simple stochastic,
mean-payoff and parity games, and for the related problems identified by
Soleymani and Farina.

## Repository layout

| Path | Contents |
| --- | --- |
| [`explicit_lp_fixedpoints.pdf`](explicit_lp_fixedpoints.pdf) | Compiled paper |
| [`paper/`](paper) | LaTeX source (`main.tex` plus appendix files) and bibliography |
| [`certificates/transport/`](certificates/transport) | Parameter rows, recursion schedules, and exact checkers |

The checkers in `certificates/transport/`:

| File | What it checks |
| --- | --- |
| `check.py` | The original parameter rows (`adaptive_rows`) and the two single-root schedules (`fp_schedule`, `lp_schedule`), with exact rational arithmetic |
| `rank_check.py` | The adaptive suffix measure certificate for each parameter row; `check.py` uses it |
| `envelopes/check.py` | The additional rows in `envelopes/rows` with their policies, using outward-rounded interval arithmetic (`envelopes/intervals.py`) |
| `suffix.py` | The grouped fixed-point schedule; it certifies the dimension exponent $D < 29.66622$ and the precision exponent $E < 27.875$ |

The paper's "Exact finite verification" subsection and its appendices describe
the file formats and what each check establishes. These are exact
arithmetic checks, not formal proof verification.

## Reproducing the checks

The checkers need only Python 3 and its standard library. We tested them
with Python 3.15.

```sh
make verify
```

This runs the following commands:

```sh
cd certificates/transport
python3 check.py            # original rows and single-root schedules (~8 s)
python3 envelopes/check.py  # additional rows (~17 s)
python3 suffix.py           # grouped fixed-point schedule (<1 s)
```

On success, `check.py` prints `verified adaptive row …` for each row and then
the schedule summaries. `envelopes/check.py` prints `Verified arity 3` through
`Verified arity 6`. `suffix.py` ends with:

```
Certified D < 29.66622 and E < 27.875.
```

A failed check raises an `AssertionError`.

## Building the paper

You need a TeX distribution with `pdflatex` and `latexmk`:

```sh
make pdf
```

This compiles `paper/main.tex` and copies the result to
`explicit_lp_fixedpoints.pdf`.

## Citation

```bibtex
@misc{hajiaghayi2026explicit,
  author = {Hajiaghayi, Mohammad and Mittal, Danny},
  title  = {Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points},
  year   = {2026},
  howpublished = {\url{https://github.com/TlatoaniHJ/linear-programming-bounds}}
}
```

## AI assistance

The paper's "Disclosure of AI assistance" section describes how AI tools were
used in preparing the manuscript and the checkers.

## License

- The paper (the text, the LaTeX source in `paper/`, and the PDF) is licensed
  under [CC BY 4.0](paper/LICENSE).
- The code and data in `certificates/` are licensed under the [MIT License](LICENSE).
