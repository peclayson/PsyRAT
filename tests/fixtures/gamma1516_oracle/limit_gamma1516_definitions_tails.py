#!/usr/bin/env python3
"""Simulations behind the evaluability limits of PsyRATGamma1516Definitions.

QUESTION
--------
The Monte Carlo definition check (R4 check A3) compares a closed form with the mean of R
replicate means and refers (closed form - mean)/SE to a t distribution with R - 1
degrees of freedom at a very small two-sided level (0.001/150 per comparison in the
unit tests). The block estimates are products of lognormal and Gamma quantities and
are right-skewed, at some parameter sets extremely so. When is the t reference still
defensible, and what should the code do when it is not?

WHAT GOVERNS THE ERROR OF THE t REFERENCE
-----------------------------------------
For a one-sample t statistic from n independent observations with skewness gamma, the
leading (Edgeworth) correction to its distribution is proportional to gamma/sqrt(n).
Here the observations are the R replicate means, each the mean of N/R blocks with
skewness gamma_block*sqrt(R/N), so the correction is proportional to

        g = gamma_block / sqrt(N),        N = total number of blocks,

the skewness of the grand mean. To first order it does not depend on how the N blocks
are split into replicates. More replicates therefore do not remove the skewness error;
they make the SE estimate more stable and lower the critical value.

PART A (replicate level, at the actual critical values)
    Replicate means are drawn from a shifted Gamma distribution with the required
    skewness (the mildest tail a positive skew can have), for R = 40 and R = 200, and
    the frequency of |T| > critical value is compared with the nominal 0.001/150.

PART B (block level, with a heavy tail, at a moderate level)
    Blocks are lognormal, N = 10,000 in 40 replicates, nominal two-sided level 0.001.
    For each trial the script also computes what the MATLAB class reports: the sample
    skewness of the grand mean, g-hat = (block skewness)/sqrt(N), and the influence of
    the largest block, max|x - mean|/(sd*sqrt(N)), which is the number of standard
    errors by which that one block moves the grand mean. It then reports the rejection
    frequency among the trials that pass candidate limits. This shows what the limits
    buy when the tail is heavy enough that g-hat itself is unreliable.

The limits adopted in PsyRATGamma1516Definitions.evaluabilityLimits are read off the
recorded output (limit_gamma1516_definitions_tails.output.txt); the reasoning is in
that method's comments.

    python3 limit_gamma1516_definitions_tails.py            # both parts (about 20 minutes)
    python3 limit_gamma1516_definitions_tails.py --part A
    python3 limit_gamma1516_definitions_tails.py --part B

Critical values were computed in R 4.4.2: qt(1 - 0.001/150/2, 39) = 5.199248,
qt(1 - 0.001/150/2, 199) = 4.627386, qt(1 - 0.001/2, 39) = 3.558120.
"""

import argparse
import math
import time

import numpy as np

CRIT = {40: 5.199248, 200: 4.627386}
NOMINAL = 0.001 / 150
CRIT_MODERATE = 3.558120          # t39, two-sided level 0.001
NOMINAL_MODERATE = 0.001


def part_a(trials_by_r, grid, seed=20261119):
    rng = np.random.default_rng(seed)
    print("PART A: replicate means with Gamma-shaped skewness; nominal two-sided level {:.3g}".format(NOMINAL))
    print("  T = (true mean - mean of replicates)/SE; 'high' = T > crit (the mean fell short)")
    for R, trials in trials_by_r.items():
        crit = CRIT[R]
        for g in grid:
            t0 = time.time()
            high = low = 0
            done = 0
            chunk = max(1, int(4e7 // R))
            while done < trials:
                n = min(chunk, trials - done)
                if g == 0:
                    x = rng.standard_normal((n, R))
                    mu = 0.0
                else:
                    gamma_rep = g * math.sqrt(R)          # skewness of one replicate mean
                    k = 4.0 / gamma_rep ** 2               # Gamma shape with that skewness
                    x = rng.standard_gamma(k, size=(n, R))
                    mu = k
                t = (mu - x.mean(axis=1)) / (x.std(axis=1, ddof=1) / math.sqrt(R))
                high += int(np.count_nonzero(t > crit))
                low += int(np.count_nonzero(t < -crit))
                done += n
            total = (high + low) / trials
            print("  R = {:3d}, g = {:.3f}: {:9d} trials, high {:5d}, low {:5d}, "
                  "frequency {:.3e} = {:.2f} x nominal (+/- {:.2f})  [{:.0f} s]".format(
                      R, g, trials, high, low, total, total / NOMINAL,
                      math.sqrt(max(high + low, 1)) / trials / NOMINAL, time.time() - t0))


def part_b(trials, sigmas, seed=20261120):
    rng = np.random.default_rng(seed)
    R, per = 40, 250
    N = R * per
    g_limits = (0.01, 0.02, 0.05)
    i_limits = (0.1, 0.25, 0.5)
    print("\nPART B: lognormal blocks exp(sigma*Z), N = {} in {} replicates; nominal two-sided level {:.3g}".format(
        N, R, NOMINAL_MODERATE))
    for sigma in sigmas:
        t0 = time.time()
        w = math.exp(sigma ** 2)
        true_mean = math.exp(sigma ** 2 / 2)
        true_skew = (w + 2) * math.sqrt(w - 1)
        stats = []
        done = 0
        chunk = 2000
        while done < trials:
            n = min(chunk, trials - done)
            x = np.exp(sigma * rng.standard_normal((n, N)))
            reps = x.reshape(n, R, per).mean(axis=2)
            t = (true_mean - reps.mean(axis=1)) / (reps.std(axis=1, ddof=1) / math.sqrt(R))
            m = x.mean(axis=1, keepdims=True)
            d = x - m
            sd = np.sqrt((d ** 2).sum(axis=1) / (N - 1))
            skew = (d ** 3).mean(axis=1) / (d ** 2).mean(axis=1) ** 1.5
            ghat = skew / math.sqrt(N)
            influence = np.abs(d).max(axis=1) / (sd * math.sqrt(N))
            stats.append(np.column_stack([t, ghat, influence]))
            done += n
        s = np.vstack(stats)
        reject = np.abs(s[:, 0]) > CRIT_MODERATE
        print("  sigma = {:.2f}: block skewness {:.2f}, true g = {:.4f}; median g-hat {:.4f}, median influence {:.3f}; "
              "rejections {:.2f} x nominal (high {:d}, low {:d})  [{:.0f} s]".format(
                  sigma, true_skew, true_skew / math.sqrt(N), np.median(s[:, 1]), np.median(s[:, 2]),
                  reject.mean() / NOMINAL_MODERATE, int((s[:, 0] > CRIT_MODERATE).sum()),
                  int((s[:, 0] < -CRIT_MODERATE).sum()), time.time() - t0))
        for gl in g_limits:
            for il in i_limits:
                ok = (np.abs(s[:, 1]) <= gl) & (s[:, 2] <= il)
                if ok.sum() == 0:
                    print("      limits g-hat <= {:.2f}, influence <= {:.2f}: evaluable in 0.000 of trials".format(gl, il))
                    continue
                print("      limits g-hat <= {:.2f}, influence <= {:.2f}: evaluable in {:.3f} of trials; "
                      "rejections among them {:.2f} x nominal ({:d} of {:d})".format(
                          gl, il, ok.mean(), reject[ok].mean() / NOMINAL_MODERATE, int(reject[ok].sum()), int(ok.sum())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=("A", "B", "both"), default="both")
    parser.add_argument("--quick", action="store_true", help="a tenth of the trials")
    args = parser.parse_args()
    scale = 0.1 if args.quick else 1.0
    if args.part in ("A", "both"):
        part_a({40: int(1e8 * scale), 200: int(3e7 * scale)}, (0.0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20))
    if args.part in ("B", "both"):
        part_b(int(2e5 * scale), (0.30, 0.50, 0.75, 1.00, 1.50))
