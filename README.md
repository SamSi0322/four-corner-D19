# Four-Corner Rational Distance Problem (Guy D19)

Two papers on the unit-square four-corner rational distance problem.

## Paper I: Mixed Parity, Diagonal Denominator, and the Pell-Chord Genus-Five Obstruction

Unconditional necessary conditions and a reduction of the residual obstruction to a non-fixed Pell-chord involution on a family of arithmetic-genus-five curves. Submitted to *Journal of Number Theory*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20009314.svg)](https://doi.org/10.5281/zenodo.20009314)

## Paper II: Elliptic Decomposition of the Pell-Chord Genus-Five Obstruction

Structural follow-up: decomposes the residual genus-five curve into full-2-torsion elliptic pieces via 2-isogeny and Kani-Rosen Jacobian factorization; reduces the four-corner problem to a two-variable Pythagorean-slope exclusion.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20028870.svg)](https://doi.org/10.5281/zenodo.20028870)

## Files

```
main.tex     -- Paper I LaTeX source (amsart)
main.pdf     -- Paper I compiled PDF (19 pages)
paper2.pdf   -- Paper II compiled PDF (9 pages)
code/        -- machine-verification scripts (Python+SymPy)
```

## Compile

```
pdflatex main.tex
pdflatex main.tex
```

## Verification scripts (used by the proofs)

All polynomial identities used in the elementary reductions are machine-verified by short SymPy scripts. Run from `paper_clean/code/`:

```
python verify_identities.py        # distance formulas in (w, sigma) -> Lemma 2.3
python verify_groebner.py          # Pell auto-square structure, arithmetic non-eliminability
python verify_reduction_rigorous.py # the two squareclass identities (B,C) <-> (B_core,C_core),
                                     #   the w + sigma = 2*E_1*E_2 identity (Pillar 8),
                                     #   symbolic Mobius-involution invariance for both
                                     #     B_core, C_core under both lambda- and t-involutions
                                     #     (Pillar 7), numerical sanity (Pillar 5).
python verify_parity_family.py     # the N_C - 4*N_B factorization (Lemma 4.1) and the
                                     #   four explicit B_core values at the algebraic
                                     #   family t-values (Proposition 5.1).
```

Python 3.10+ with `sympy`. No external CAS required.

## Optional / experimental

The folder also contains `verify_chain.py`, which independently verifies an alternative 8-step birational chain from the four-distance system to the curve $C_{sw}: y^2 = w^8 - 6w^6 + 13w^4 - 8w^2 + 4$. **This script is not used by the proofs in `main.tex`** and is included only as supplementary background.

## Main results

Let $\mathcal{S} = \{(x, y) \in \mathbb{Q}^2 \cap (0, 1)^2 : PA, PB, PC, PD \in \mathbb{Q}\}$ for the unit square with $A=(0,0)$, $B=(1,0)$, $C=(0,1)$, $D=(1,1)$.

### Reductions

**Theorem 3.8 (Reduction).** Any $(x, y) \in \mathcal{S}$ admits rational $(\lambda, t)$ with $\lambda \notin \{0, 1, 2\}$, $\lambda^2 \neq 2$, $t^2 \neq 2$, $E_1(\lambda, t) E_2(\lambda, t) \neq 0$ (automatic), and $B_{\text{core}}(\lambda, t), C_{\text{core}}(\lambda, t) \in \mathbb{Q}^{\times 2}$.

### Unconditional obstructions on $\mathcal{S}$

**Theorem 6.1 (Mixed parity + off-family).** Any $(x, y) \in \mathcal{S}$ has $\lambda = a/b, t = c/d$ in lowest terms with:
1. $a$ and $c$ of opposite parities;
2. $t \notin \{\lambda - 2, -\lambda, -(\lambda - 2)/(\lambda - 1), -\lambda/(\lambda - 1)\}$.

**Theorem 6.2 (Diagonal denominator).** At least one of $x - y$ or $x + y - 1$ has lowest-terms denominator divisible by $12$.

**Proposition 4.5 (Exact 2-adic criterion).** Both $B_{\text{core}}, C_{\text{core}} \in \mathbb{Q}_2^{\times 2}$ if and only if $a, c$ have opposite parities.

**Proposition 4.6 (Exact 3-adic criterion).** Both $B_{\text{core}}, C_{\text{core}} \in \mathbb{Q}_3^{\times 2}$ if and only if $E_1^h(a,b,c,d) E_2^h(a,b,c,d) \equiv 0 \pmod 3$.

### Compression to final reformulation

**Theorem 7.7 ($S$-slope normal form).** The residual open-locus squareclass obstruction is equivalent to the existence of $\alpha_i \in S = \{\alpha \in \mathbb{Q}_{>0} : 1 + \alpha^2 \in \mathbb{Q}^{\times 2}\}$ with $\alpha_1 \alpha_2 = \alpha_3 \alpha_4 = \alpha_1 + \alpha_3 - 1$ and chamber $0 < \alpha_1, \alpha_4 < 1$. This is Love's *square four-distance* entry (Table 1 of *J. Number Theory* **269** (2025)), marked Unknown.

**Theorem 8.3 (Split-support).** The gap variable $\Delta = v - u$ has support contained in primes $p \equiv 1, 7 \pmod 8$ (the odd split primes of $\mathbb{Q}(\sqrt 2)$); the ramified prime $2$ is excluded.

**Theorem 8.4 (Fermat exclusion of $\Delta = 1$).** The self-dual fiber $\Delta = 1$ is excluded by Fermat's right-triangle theorem.

**Theorem 9.3 (Pell-chord involution).** The Pell-chord map $\tau(X, Y) = ((X + Y - 2)/(Y - X), (X + Y + 2)/(Y - X))$ is an involution: $\tau^2 = \mathrm{id}$. Its fixed locus is exactly $Y - X = 2$, equivalent to $\Delta = 1$.

The residual obstruction, called the **non-fixed Pell-chord genus-five obstruction**, is the absence of non-trivial $2$-cycles of $\tau$ on $\mathcal{P}^2$ inside the chamber, where $\mathcal{P} = \{X \in \mathbb{Q} : X^2 + 1 \in 2 \mathbb{Q}^{\times 2}\}$.

## What this paper does NOT claim

- Does not solve the four-corner problem.
- Does not prove $\mathcal{S} = \varnothing$.
- The genus-five obstruction is identified but not closed; standard elementary tools (descent, primitive divisors, Fermat-style square-area arguments) are shown to be structurally insufficient (§9.4).

## License

- Paper content (`main.tex`, `main.pdf`, `README.md`): [CC BY 4.0](LICENSE-CC-BY-4.0)
- Code (`code/`): [MIT](LICENSE-MIT)

See [LICENSE](LICENSE) for the summary.

## Citation

```
Yuan Si. "Mixed Parity, Diagonal Denominator, and the Pell-Chord Genus-Five
Obstruction for the Four-Corner Rational Distance Problem." 2026.
https://doi.org/10.5281/zenodo.20009314

Yuan Si. "Elliptic Decomposition of the Pell-Chord Genus-Five Obstruction
for the Four-Corner Rational Distance Problem." 2026.
https://doi.org/10.5281/zenodo.20028870
```
