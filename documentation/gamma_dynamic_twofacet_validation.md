# Recovery evidence for Gamma dynamic two-facet differences

## Generalizability (G) in analyses 15 and 16

Two independent balanced synthetic panels tested the same planted parameters with 40 participants per panel, two occasions, two events, 50 trials per event per occasion and one standardized moderator. The projected design used random trial and occasion facets. Both four-chain fits passed the required convergence checks with zero divergences. Analyses 15 and 16 shared the same model, data and draws. Each used its own reporting checks.

The accuracy criterion was absolute error at most 0.10 in the posterior mean. For population-marginal group G, the six prespecified comparisons passed. For analysis 16, the mean of the 40 participant G estimates, each evaluated at that person's moderator and counts, passed on both panels. Individual estimates were scored descriptively. Evidence for the participant mean does not establish individual accuracy.

| Target | Planted G | Panel 1 estimate | Panel 2 estimate |
|---|---:|---:|---:|
| Group, moderator −1.5 | 0.7493 | 0.7548 | 0.8395 |
| Group, moderator 0 | 0.7585 | 0.7559 | 0.8117 |
| Group, moderator +1.5 | 0.7700 | 0.7486 | 0.7808 |
| Mean of participant G, analysis 16 | 0.7599 and 0.7593 respectively | 0.7543 | 0.8111 |

These results support reporting G with the stated scope. Accuracy for other designs, moderator values, planted parameter sets and single participants remains unestablished by this study.

## Dependability (D) with two fitted occasions

**CS and CES dependability include occasion main-effect variation.** Two fitted occasions supply little information about that component, so D can depend strongly on the occasion prior. Report the fitted occasion count and uncertainty interval with each estimate. Changing the projected occasion count adds no information to the fit. CE holds occasions fixed. [Worked Gaussian and Gamma comparisons](manual/appendix-e_two-occasion-dependability.md)

In the G study, group D missed the 0.10 point-error criterion in one of six comparisons (0.754 estimated, 0.612 planted). In a second study, each of two panels tested one prespecified group D target at the center moderator. Each panel again had 40 participants, two occasions and 50 trials per event per occasion. The low-panel fit passed convergence and missed recovery. On the high panel, the software refused the fit because the required convergence statistics were unavailable for 32 constant intercept–slope covariances. Neither panel met the combined convergence and recovery rule for Gamma D. The refusal stands for both analyses. Neither result establishes that the occasion prior caused the point-error miss.

| Population-marginal group D | Low panel | High panel |
|---|---:|---:|
| Planted | 0.434 | 0.661 |
| Gamma posterior mean returned by the workflow | 0.548 | Fit refused |
| Arithmetic group D | 0.341 | 0.613 |

The arithmetic cross-check used the observed event 1 minus event 2 difference for the 24 participants at the center moderator in each panel. Both estimates met the prespecified 0.10 tolerance. Each target was tested once. The cross-check applies to a balanced, fully crossed group at the target moderator and does not estimate individual D. [Cross-check method in the manual](manual/15_advanced-designs.md#arithmetic-cross-check-for-balanced-group-d)

### Later results (December 22, 2026)

**The refusal was a software error.** The 32 covariances were exactly zero in every draw because the moderator is orthogonal to the intercept, so R-hat and ESS cannot exist for them. The check was changed to recognize them as structural zeros, and the same high-panel data then passed, with D = 0.652 for the planted 0.661. The program used since 2026-12-25 does not save these covariances, so the case cannot arise any more. The recorded outcome of the study above does not change.

**D over occasions was not recovered in repeated simulation.** The two planted parameter sets were simulated 200 times each and fitted with four chains of 1,000 warmup and 2,000 saved draws. Two high-target fits missed the ESS rule and were left out.

| Group coefficient at the center moderator, 50 trials | Planted | Mean estimate | SD of the estimates | Off by more than .10 | 95% interval holds the planted value |
|---|---:|---:|---:|---:|---:|
| D over occasions, two occasions, low target | .434 | .553 | .106 | 60% | 190 of 200 |
| D over occasions, two occasions, high target | .661 | .605 | .092 | 32% | 194 of 198 |
| D over occasions, one occasion, low target | .280 | .408 | .104 | 58% | 190 of 200 |
| D over occasions, one occasion, high target | .504 | .461 | .095 | 35% | 194 of 198 |
| G over occasions, two occasions, low target | .742 | .720 | .078 | 18% | 195 of 200 |
| G over occasions, two occasions, high target | .752 | .737 | .076 | 20% | 188 of 198 |
| D within one occasion, low target | .948 | .951 | .011 | 0% | 182 of 200 |
| D within one occasion, high target | .947 | .950 | .012 | 0% | 183 of 198 |

The two targets differ in one planted value, the correlation between the two events' occasion effects (−.7 and +.7). Two occasions carry almost no information about it: its 95% posterior intervals were about 1.6 wide, out of a possible 2. The estimates of D over occasions therefore moved toward each other (.553 and .605 for planted values .434 and .661). The error comes from the posterior distribution itself. A separate calculation of that distribution predicted it (+.113 and −.065), and the chains had converged. None of the three priors on the occasion SDs that were compared removes it for both targets, because each moves both estimates in the same direction. The intervals held the planted value about as often as they should because they are wide.

**With 20 recorded occasions the errors were smaller but not gone.** These data sets had 40 participants and 5 trials per event and occasion, 100 for each target; two fits of each target missed the ESS rule and were left out. For the same score (50 trials, two occasions) D averaged .471 for the planted .434 and .629 for the planted .661. It was off by more than .10 in 33% and 18% of the data sets, and the 95% intervals held the planted value in 95 and 93 of 98. G averaged .749 for .742 and .745 for .752, and was off by more than .10 in 3% and 8%. By the rule of the study, which allows one failed fit in 100, these results do not count as recovery.

D and G within one occasion (CE) hold the occasion fixed, so that correlation hardly matters for them. Their estimates were close to the planted values, although their 95% intervals held the value in only 88% to 92% of the data sets. A separate calculation of the posterior gives 93% to 95% for this design. In these 400 data sets the simulated effects happened to favor high values. An adjustment for the event means, planned beforehand, did not explain the shortfall. One for all simulated effects, made after that reading, gives about 91% to 94%.

**These fits used earlier sampling coordinates.** Since 2026-12-25 analyses 15 and 16 are sampled in the coordinates of analyses 10 and 18. The model, the priors and the reported quantities are the same, so the results above stand. In 128 smaller simulated data sets the posterior means of G and D from the two programs differed by at most .020, which is within Monte Carlo error. PsyRAT accepted the result of the earlier program in 37 of them, because one divergent transition or a chain that stands still is enough for a refusal, and that of the present one in 128; G and D of the refused results were nearly the same. [Coordinates of the sampler](gamma_dynamic_twofacet_derivation.md#coordinates-of-the-sampler)

## Earlier checks and scope

Earlier 12-occasion simulations passed specified numerical and prior-tail sensitivity screens. Earlier few-occasion fits included failures, and the broader recorded validation stopped at its required sampling check (A6). Those results remain part of the release assessment. The shipped priors and fit-refusal rules apply to both coefficients. [Prior specification](priors_and_sensitivity.md) · [Model derivation](gamma_dynamic_twofacet_derivation.md)
