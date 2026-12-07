# Methods in plain language

Equation numbers follow the paper. Masses are in µg, and diameters and lengths in mm. Densities are computed in µg/mm² and reported in µg/cm² (×100).

## Core definition

**Eq. 1. Density.** The modeled luminal surface of a stent of diameter D and length L is an ideal cylinder with area A = πDL. Theoretical drug density is ρ = M / A, the labeled drug mass spread evenly over that surface. It is a labeling-geometry quantity. It says nothing about how much drug enters the vessel wall, or about safety or outcomes.

**Eq. 2. Linear loading.** λ = M/L is the drug per millimetre of stent, so ρ = λ / (πD). Diameter enters only through the circumference.

## Expansion

**Eq. 3. Within a family.** All diameters in a design family carry the same mass at a given length. Their densities therefore scale inversely with diameter: ρ(Da)/ρ(Db) = Db/Da.

**Eq. 4. General dilution.** Expanding from (D0, L0) to (Df, Lf) lowers density by 100(1 − D0L0 / (DfLf)) percent. Shortening (Lf < L0) partly offsets the expansion.

**Eq. 5. Dilution at fixed length.** 100(1 − D0/Df). Example: a 3.00 mm stent expanded to 3.50 mm loses 14.3% of its density.

**Eq. 6. Maximum dilution.** The smallest family member expanded to the family's labeled post-dilation limit: 100(1 − Dmin/Dlim).

## Smaller stent overexpanded vs larger stent selected

At a family boundary, an operator can overexpand the largest stent of the smaller family (S) or select the smallest stent of the next family (B). Both end at the same final diameter Dt and length L, so only their masses differ.

**Eq. 7. Deficit.** Δ_SB = 100(1 − MS/MB): how much lower S's density is, relative to B.

**Eq. 8. Extra drug.** J = 100(MB/MS − 1): how much more drug B carries, relative to S. The two are linked by Δ = 100J/(100 + J). For example, 30% extra drug corresponds to a 23.1% deficit.

**Eq. 9. Eligible families.** A family can reach a target Dt if it has a nominal size ≤ Dt whose own labeled limit is ≥ Dt.

**Eq. 10. Iso-density diameter.** D_iso = Dt·MB/MS is how far B would have to be expanded to fall to S's density at Dt. If D_iso exceeds B's labeled limit, B cannot be diluted down to S's level within labeling.

**Eq. 11. Break-even foreshortening.** s* = 1 − MS/MB is the fractional shortening of S that would offset its mass deficit.

## Length dependence

**Eq. 12–13. Linear fit.** Within each family, the labeled mass is fitted as M = a + bL by ordinary least squares. The slope b is the incremental drug per millimetre. R² and the maximum absolute residual show how linear the labeled table is. The λ ratio (M/L at the shortest length divided by M/L at the longest) shows whether short stents carry proportionally more drug per millimetre.

**Eq. 14. Long-stent limit.** As L grows, the intercept becomes negligible and the deficit tends to Δ∞ = 100(1 − bS/bB).

## Uncertainty

**Eq. 15–17. Monte Carlo.** Each stent's mass, deployed diameter and length are perturbed independently: M̃ = M(1 + ε_M), D̃ = Dt + ε_D, L̃ = L(1 + ε_L), with normal ε. The simulated deficit is Δ̃ = 100(1 − M̃_S D̃_B L̃_B / (M̃_B D̃_S L̃_S)). We report its 2.5th, 50th and 97.5th percentiles and P̂ = P(Δ̃ > 0), the probability that the overexpanded smaller stent ends up with the lower density. These are simulated intervals under assumed distributions. They differ from the catalog-length ranges shown in Fig. 2.

**Eq. 18. Analytic variance.** For small perturbations, the log density ratio has variance σ² ≈ 2σ_M² + 2(σ_D/Dt)² + 2σ_L² (independent deployment). Under *common geometry* (both stents reach the same D and L), only mass varies: σ = √2·σ_M.

**Eq. 19. Analytic probability and interval.** P ≈ Φ(−ln(MS/MB)/σ), and the 95% interval is Δ± ≈ 100(1 − (MS/MB)e^(∓1.96σ)). Table VI reports the minimum P across matched lengths for low, base and high uncertainty, and `analytic_vs_mc.csv` compares this approximation with the Monte Carlo.

## Appendix

**Eq. A1.** After an expansion ratio α and fractional shortening s, density changes by the factor 1/(α(1 − s)).

**Eq. A6.** The lateral area of a conical frustum, π(r1 + r2)√(ℓ² + (r2 − r1)²). It is provided for tapered-vessel extensions and is not used in the results.
