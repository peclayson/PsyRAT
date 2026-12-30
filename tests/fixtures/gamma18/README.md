# Numbers of TestGamma18SharedShape

`components.csv` holds the seven variance and covariance components of analysis 18, `scores.csv` the
covariance of the mean scores, G and D. They belong to the made-up population in `population()` of
`tests/TestGamma18SharedShape.m`, at moderator values -1, 0 and 1 and copula correlations -.5, 0 and .6 of
the two scores of a trial, for 20 trials per event and 2 visits.

The tables were written on 2026-12-04 with the component functions of this toolbox, so by themselves they
show that a result is unchanged, not that it is right. Two calculations that use none of these functions
gave the same numbers: a numerical integration in MATLAB (2026-12-04, within 1.7e-13) and a program in
Python, written from the model (2026-12-22, within 3.3e-13). The reference functions at the end of
`tests/TestGammaPairedModeratedResults.m` state the formulas once more.
