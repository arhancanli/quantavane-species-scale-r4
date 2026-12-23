# The R⁴ coefficient of maximal supergravity and the species scale below eight dimensions

**Arhan Canli** (Quantavane). Preprint, version 1.1, 23 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Van de Heisteeg, Vafa, Wiesner and Wu ([2310.07213](https://arxiv.org/abs/2310.07213)) proposed that the species scale Λ, where effective gravity breaks down, obeys |∇Λ|²/Λ² ≤ 1/(D-2) at every point of the moduli space. They tested this in D = 10, 9, 8 dimensions with the exact coefficient F of the R⁴ term in maximal supergravity, Λ = (F/F₀)^(-1/6). The paper asks what happens if the same coefficient, at zero energy, is used for D = 7, ..., 3.

**Scope first.**
- This does not contradict the proposal. It concerns one way to define the species scale, which the authors of the proposal use only for D ≥ 8.
- Later papers with authors of the proposal ([2403.18005](https://arxiv.org/abs/2403.18005), [2405.00083](https://arxiv.org/abs/2405.00083)) define Λ with a coefficient evaluated at Λ itself. The results show, with exact functions, that for R⁴ and D ≤ 7 the zero-energy coefficient cannot be used without this step, a subtraction or a replacement.
- In D = 8 the authors of the proposal report the failure of the plain coefficient themselves, and repair it by a subtraction. They state the subtraction as a general rule, so the plain coefficient for D ≤ 7 is not their proposal.

## Results
"Slope" is |∇Λ|²/Λ².

| D | Λ from the zero-energy R⁴ coefficient | Status |
|---|---|---|
| 7, 6, 5, 4, 3 | F takes both signs | known: Bossard and Loty, [2308.02847](https://arxiv.org/abs/2308.02847); short proof included |
| 7, 6, 5, 4, 3 | Λ is undefined on an open set, and the slope is unbounded next to it | proved |
| 7, 6, 5, 4, 3 | the bound fails at arbitrarily weak string coupling, on an open set of torus moduli, for F + C with any constant C (small excess, the limit itself is right) | proved |
| 4 | one large circle: slope tends to 4/3 of the bound | proved |
| 3 | one large circle: slope tends to 25/18 of the bound | proved |
| 5 | one large circle: slope tends to the bound, from above in part of the moduli space | proved |

"Proved" means: proved from published properties of the coefficient (its Laplace equation and its expansions in these limits, [1001.2535](https://arxiv.org/abs/1001.2535), [1004.0163](https://arxiv.org/abs/1004.0163)), which are quoted.

**A replacement.** Add up (string scale)^(-6p) and (eleven-dimensional Planck mass)^(-6p) over all duality frames, for a large enough p. The scale Λ defined by this sum is positive, smooth and duality invariant, and it satisfies the bound at every point for D = 8, ..., 3 (proved). In D = 8 and 7 it equals the lowest of these scales up to bounded factors (proved). It is a choice: it is not derived from an amplitude.

**Numerical only.** In D = 7 the coefficient is negative on about 76 percent of the moduli space (1200 random points, standard error 1 percent). At one point used outside a reduced duality frame, the subtracted D = 8 function (eq. 6.8 of 2310.07213) has slope 1.0307 times the bound; in the reduced frame it is below the bound.

## The idea
With one large circle, a loop of Kaluza-Klein states of mass m contributes m^(D-8) to the coefficient. This is field theory and says nothing about the species scale, but for D < 7 it dominates. Read as a scale it has slope (8-D)²(D-1)/(36(D-2)), which is above 1/(D-2) for D = 4 and 3.

The replacement satisfies the bound because its gradient is a weighted average of vectors that are not longer than the bound allows. This works for every convergent sum of positive terms that satisfy the bound one by one. The R⁴ coefficient is such a sum for D = 10 and 9. For D ≤ 7 it is defined by analytic continuation, and the positivity is lost, as Bossard and Loty point out.

## Earlier work
The sign is due to Bossard and Loty; see also Armanini, Guerrieri and Häring ([2612.37743](https://arxiv.org/abs/2612.37743)). That light states can dominate such coefficients is in 2310.07213, 2403.18005 and 2405.00083; see also [2310.07708](https://arxiv.org/abs/2310.07708), [2501.14880](https://arxiv.org/abs/2501.14880) and [2506.03253](https://arxiv.org/abs/2506.03253), and Michinobu ([PTEP 2026, 113B04](https://doi.org/10.1093/ptep/ptag187)) for curvature-squared terms in four dimensions, a reference added in version 1.1. As far as we know the statements on the slope, the ratios and the replacement are new. The search covered the papers that cite the sources, most of them by title and abstract only. If you know an earlier result of this kind, please open an issue and it will be credited.

## What a reader should check
Section 2 (which function is meant, and why its sign is not a convention), the expansions quoted in eqs. (7) and (8) of the paper, and the proof of Theorem 5.

## Programs
No proof depends on them. Each ends with one RESULT line and contains a control that must fail.

| File | Content | Time |
|---|---|---|
| `exact_exponents.py` | exponents, eigenvalues, domains of convergence for D = 3, ..., 8 in exact fractions | under 1 s |
| `fourier_bessel.c` | D = 10, 9, 8, 7: Bessel expansions, analytic gradients | under 1 s |
| `theta_splitting.py` | the same functions by theta splitting and finite differences; one-loop integrals; one large circle (needs numpy) | about 1 s |
| `replacement.c` | the D = 7 coefficient at random points; the replacement in D = 7 and 8 | under 1 s |

    cd programs
    ./run_and_check.sh python3 exact_exponents.py
    ./run_and_check.sh python3 theta_splitting.py
    cc -O2 -o fourier_bessel fourier_bessel.c -lm && ./run_and_check.sh ./fourier_bessel
    cc -O2 -o replacement replacement.c -lm && ./run_and_check.sh ./replacement

## Use of AI
Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
