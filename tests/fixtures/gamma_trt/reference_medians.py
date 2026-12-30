#!/usr/bin/env python3
"""The right answer for the scores of TestGammaDiffTrtLsRecovery, computed without PsyRAT and without Stan.

WHAT IT COMPUTES
    testCrossParameterizationIdentitiesHold fits the same simulated scores with both noise forms of
    Gamma analysis 10 (persons x occasions x trials, two events, separate trials). Because the scores
    are always the same, the right answer is known. This script computes it, and the test compares each
    fit with it: the posterior medians of the six variance components of each event, and the averages of
    G and D of the difference score across trials and occasions (relative and absolute error).

MODEL (written from the definition; the priors are those of PsyRAT)
    A score is gamma distributed with mean m and shape a. For each of the two events
        log m = b + person + occasion + trial + person x occasion + person x trial + occasion x trial
        form "ls":  a = (m / s)^2   with  log s  = c + w     (s: residual SD of a person)
        form "nu":  a = nu / 2      with  log nu = c + w     (nu: degrees of freedom of a person)
    Every effect is normal and correlated between the events. The two person effects and the two w of a
    person share one 4 x 4 correlation matrix. All correlation matrices are uniform.
        SDs of the effects on log m   half-t(3, 0, .35)
        SDs of w                      half-t(3, 0, .5) in "ls",  half-t(3, 0, 1) in "nu"
        b                             normal(log of the event's average score, .5)
        c in "ls"                     normal(log of the event's average score + .5 (log 2 - log 18), .5)
        c in "nu"                     normal(log 18, .75)

METHOD
    Random-walk Metropolis steps for the effects and the SDs, with two additions that let the chains mix:
    shifts between an effect and the effects nested in it (they leave every score's mean as it is), and
    steps that scale the effects of one factor together with their SD.

USAGE
    In MATLAB, stop the test after the line that simulates dataTbl and write the scores:
        writematrix(dataTbl.meas, 'scores.csv')
    Then:  python3 reference_medians.py scores.csv [SWEEPS]     (default 20,000 for each of 8 chains)
    Needs Python 3 and numpy; about 15 minutes on eight cores. The seed is fixed. On another computer the
    numbers can differ slightly. The simulation error printed beside them is one standard error.

WHEN THE TEST'S SIMULATION OR A PRIOR OF ANALYSIS 10 CHANGES ON PURPOSE
    This script holds its own copy of both. Make the same change here first. Priors: the first lines of
    run_chain and LOG_18; the 3 degrees of freedom of the half-t priors are in log_prior_of_matrix and in
    step 3. Design: PERSONS, OCCASIONS, TRIALS. Then run it and replace the numbers in the test.
"""
import math
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"                      # one thread per chain; the chains run side by side
from concurrent.futures import ProcessPoolExecutor

import numpy as np

PERSONS, OCCASIONS, TRIALS = 70, 4, 15
CHAINS, WARMUP = 8, 1500
LOG_18 = 2.89037                                # as PsyRAT prints it

# Scores of one event are an array person x occasion x trial. The effects of a factor have length 1 along
# every direction that the factor does not contain, so they can be added to that array directly.
SHAPE = {"person": (PERSONS, 1, 1), "occasion": (1, OCCASIONS, 1), "trial": (1, 1, TRIALS),
         "person x occasion": (PERSONS, OCCASIONS, 1), "person x trial": (PERSONS, 1, TRIALS),
         "occasion x trial": (1, OCCASIONS, TRIALS)}
NESTED = [("person", "person x occasion"), ("person", "person x trial"), ("occasion", "person x occasion"),
          ("occasion", "occasion x trial"), ("trial", "person x trial"), ("trial", "occasion x trial")]


def log_gamma(x):
    """Log of the gamma function: argument raised by 8, then Stirling's series."""
    product = x
    for i in range(1, 8):
        product = product * (x + i)
    z = x + 8
    return (z - .5)*np.log(z) - z + .5*math.log(2*math.pi) + 1/(12*z) - 1/(360*z**3) + 1/(1260*z**5) - np.log(product)


def sum_to(x, shape):
    """Sum an array person x occasion x trial over every direction in which `shape` has length 1."""
    return x.sum(axis=tuple(i for i in range(3) if shape[i] == 1), keepdims=True)


def components(mean_squared, v):
    """The six (co)variance components on the scale of the scores (order as in the test).

    v holds, for each factor, the variance of its effects on log m, or their covariance between the events.
    """
    p, o, t = (math.exp(v[f]) for f in ("person", "occasion", "trial"))
    return mean_squared*np.array([
        p - 1,                                                      # person
        t - 1,                                                      # trial
        p*t*math.exp(v["person x trial"]) - p - t + 1,              # person x trial
        p*o*math.exp(v["person x occasion"]) - p - o + 1,           # person x occasion
        o - 1,                                                      # occasion
        o*t*math.exp(v["occasion x trial"]) - o - t + 1])           # trial x occasion


def answer(form, b, c, sd, cor):
    """What the test compares: components of event 1 and 2, then G and D of the difference score."""
    v = [{f: sd[f][e]**2 for f in SHAPE} for e in (0, 1)]
    total = [sum(x.values()) for x in v]                            # variance of log m
    own = [components(math.exp(2*b[e] + total[e]), v[e]) for e in (0, 1)]
    shared = components(math.exp(b[0] + b[1] + (total[0] + total[1])/2),
                        {f: cor[f][0, 1]*sd[f][0]*sd[f][1] for f in SHAPE})

    residual = 0                                                    # both events; separate trials share no residual
    for e in (0, 1):
        s_person, s_w, r = sd["person"][e], sd["person"][2 + e], cor["person"][e, 2 + e]
        if form == "ls":                                            # average of s^2 over persons
            within = math.exp(2*c[e] + 2*s_w**2)
        else:                                                       # average of 2 m^2 / nu over all scores
            within = 2*math.exp(2*b[e] + 2*total[e] - c[e] + s_w**2/2 - 2*r*s_person*s_w)
        variance_of_m = math.exp(2*b[e] + total[e])*(math.exp(total[e]) - 1)
        residual += within + variance_of_m - own[e].sum()           # what the six components leave over

    person, trial, person_trial, person_occasion, occasion, occasion_trial = own[0] + own[1] - 2*shared
    relative = person_trial/TRIALS + person_occasion/OCCASIONS + residual/(TRIALS*OCCASIONS)
    absolute = relative + trial/TRIALS + occasion/OCCASIONS + occasion_trial/(TRIALS*OCCASIONS)
    return np.concatenate([own[0], own[1], [person/(person + relative), person/(person + absolute)]])


def run_chain(job):
    form, seed, sweeps, scores = job
    rng = np.random.default_rng([seed, form == "ls"])
    log_scores = [np.log(y) for y in scores]
    center = [math.log(y.mean()) for y in scores]
    c_center = [m + .5*(math.log(2) - LOG_18) for m in center] if form == "ls" else [LOG_18, LOG_18]
    b_sd, c_sd = .5, (.5 if form == "ls" else .75)
    t_scale = {f: np.full(2, .35) for f in SHAPE}
    t_scale["person"] = np.array([.35, .35] + ([.5, .5] if form == "ls" else [1., 1.]))

    # State. effects[factor][e] holds the effects of event e; effects["person"][2 + e] holds w of event e.
    b, c = list(center), list(c_center)
    effects = {f: [np.zeros(SHAPE[f]) for _ in t_scale[f]] for f in SHAPE}
    sd = {f: np.full(len(t_scale[f]), .2) for f in SHAPE}
    cor = {f: np.eye(len(t_scale[f])) for f in SHAPE}
    step, warming_up = {}, True

    def propose(key, shape):
        return step.setdefault(key, .1)*rng.normal(size=shape)

    def accept(key, log_ratio):
        """Metropolis decision; during the warm-up the step is tuned toward 44% accepted proposals."""
        if warming_up:
            step[key] *= math.exp(.1*(np.exp(np.minimum(log_ratio, 0)).mean() - .44))
        return np.log(rng.random(np.shape(log_ratio))) < log_ratio

    def log_likelihood(e, log_mean, log_disp):
        log_shape = 2*(log_mean - log_disp) if form == "ls" else log_disp - math.log(2)
        shape, log_rate = np.exp(log_shape), log_shape - log_mean
        value = shape*(log_rate + log_scores[e]) - log_gamma(shape) - np.exp(log_rate)*scores[e]
        return np.where(shape < 1e9, value, -np.inf)                # beyond this the formula is rounding error, and later it overflows

    def prior_given_rest(f, i):
        """Normal prior of effects[f][i] given the effects it is correlated with: precision and mean."""
        q = np.linalg.inv(cor[f]*np.outer(sd[f], sd[f]))
        return q[i, i], -sum(q[i, j]*x for j, x in enumerate(effects[f]) if j != i)/q[i, i]

    def log_prior_of_matrix(f, s, r, cross):
        """Log density of the SDs s (as log SDs) and correlations r, given the sums of products of the effects."""
        sign, log_det = np.linalg.slogdet(r)
        n = effects[f][0].size
        return (-n*(np.log(s).sum() + .5*log_det) - .5*(np.linalg.inv(r*np.outer(s, s))*cross).sum()
                + (np.log(s) - 2*np.log1p(s**2/(3*t_scale[f]**2))).sum())

    draws = np.empty((sweeps, 14))
    for sweep in range(WARMUP + sweeps):
        warming_up = sweep < WARMUP
        for e in (0, 1):
            log_mean = b[e] + sum(effects[f][e] for f in SHAPE)
            log_disp = c[e] + effects["person"][2 + e]
            ll = log_likelihood(e, log_mean, log_disp)

            # 1. The effects of each factor, all levels at once (given the rest they are independent).
            for f, shape in SHAPE.items():
                q, m = prior_given_rest(f, e)
                old = effects[f][e]; new = old + propose((f, e), shape)
                ll_new = log_likelihood(e, log_mean + new - old, log_disp)
                ok = accept((f, e), sum_to(ll_new - ll, shape) - .5*q*((new - m)**2 - (old - m)**2))
                effects[f][e] = np.where(ok, new, old)
                log_mean, ll = log_mean + effects[f][e] - old, np.where(ok, ll_new, ll)

            # 2. The w of each person, twice.
            for _ in range(2):
                q, m = prior_given_rest("person", 2 + e)
                old = effects["person"][2 + e]; new = old + propose(("w", e), old.shape)
                ll_new = log_likelihood(e, log_mean, c[e] + new)
                ok = accept(("w", e), sum_to(ll_new - ll, old.shape) - .5*q*((new - m)**2 - (old - m)**2))
                effects["person"][2 + e] = np.where(ok, new, old)
                ll = np.where(ok, ll_new, ll)

            # 3. The effects of a factor and their SD, stretched by the same amount.
            for f in SHAPE:
                old, s = effects[f][e], sd[f][e]
                stretch = float(propose(("stretch", f, e), ())); s_new = s*math.exp(stretch)
                new = old*math.exp(stretch)
                ll_new = log_likelihood(e, log_mean + new - old, c[e] + effects["person"][2 + e])
                a = 3*t_scale[f][e]**2
                if accept(("stretch", f, e), (ll_new - ll).sum() + stretch - 2*(math.log1p(s_new**2/a) - math.log1p(s**2/a))):
                    effects[f][e], sd[f][e] = new, s_new
                    log_mean, ll = log_mean + new - old, ll_new

            # 4. Shifts that change no score's mean: from the intercept to a factor, and from an effect to
            #    the effects nested in it. Given the priors the size of a shift is normal.
            for f in SHAPE:
                q, m = prior_given_rest(f, e)
                x = effects[f][e]; total = 1/b_sd**2 + x.size*q
                shift = ((x - m).sum()*q - (b[e] - center[e])/b_sd**2)/total + rng.normal()/math.sqrt(total)
                b[e] += shift; effects[f][e] = x - shift
            for f, inner in NESTED:
                q, m = prior_given_rest(f, e); q_in, m_in = prior_given_rest(inner, e)
                x, x_in = effects[f][e], effects[inner][e]; total = q + q_in*x_in.size/x.size
                shift = (q_in*sum_to(x_in - m_in, SHAPE[f]) - q*(x - m))/total + rng.normal(size=x.shape)/math.sqrt(total)
                effects[f][e] = x + shift; effects[inner][e] = x_in - shift
            q, m = prior_given_rest("person", 2 + e)
            x = effects["person"][2 + e]; total = 1/c_sd**2 + x.size*q
            shift = ((x - m).sum()*q - (c[e] - c_center[e])/c_sd**2)/total + rng.normal()/math.sqrt(total)
            c[e] += shift; effects["person"][2 + e] = x - shift

        # 5. SDs and correlations given the effects (no scores needed, so several steps each).
        for f in SHAPE:
            x = np.stack([v.ravel() for v in effects[f]]); cross = x @ x.T; k = len(x)
            now = log_prior_of_matrix(f, sd[f], cor[f], cross)
            for _ in range(3):
                for i in range(k):
                    s = sd[f].copy(); s[i] *= math.exp(propose(("sd", f, i), ()))
                    new = log_prior_of_matrix(f, s, cor[f], cross)
                    if accept(("sd", f, i), new - now): sd[f], now = s, new
                for i in range(k):
                    for j in range(i):
                        r = cor[f].copy(); r[i, j] += propose(("cor", f, i, j), ()); r[j, i] = r[i, j]
                        valid = np.linalg.eigvalsh(r)[0] > 1e-9
                        new = log_prior_of_matrix(f, sd[f], r, cross) if valid else -math.inf
                        if accept(("cor", f, i, j), new - now): cor[f], now = r, new
        if not warming_up:
            draws[sweep - WARMUP] = answer(form, b, c, sd, cor)
    return draws


if __name__ == "__main__":
    y = np.loadtxt(sys.argv[1], delimiter=",").reshape(PERSONS, 2, OCCASIONS, TRIALS)   # order of the test's table
    sweeps = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    scores = [y[:, 0], y[:, 1]]
    print("average score of each event:", *(f"{v.mean():.10f}" for v in scores))
    rows = ("person", "trial", "person x trial", "person x occasion", "occasion", "trial x occasion")
    for form, words in (("ls", "location-scale form"), ("nu", "log-nu form")):
        with ProcessPoolExecutor() as pool:
            draws = np.stack(list(pool.map(run_chain, [(form, k, sweeps, scores) for k in range(CHAINS)])))
        medians = np.median(draws[:, :, :12].reshape(-1, 12), 0).reshape(2, 6)          # event x component
        by_chain = np.log(np.median(draws[:, :, :12], 1)).reshape(CHAINS, 2, 6)
        error = 100*by_chain.std(0, ddof=1)/math.sqrt(CHAINS)
        print(f"\n{words}: medians of event 1 and event 2, with their simulation error in percent")
        for i, row in enumerate(rows):
            print(f"  {row:18s} {medians[0, i]:.3f} {medians[1, i]:.3f}   ({error[0, i]:.1f}, {error[1, i]:.1f})")
        coefficients = draws[:, :, 12:].mean(1)                                         # chain x (G, D)
        average, error = coefficients.mean(0), coefficients.std(0, ddof=1)/math.sqrt(CHAINS)
        print("  averages of G and D of the difference score, with their simulation error")
        print(f"  {'':18s} {average[0]:.3f} {average[1]:.3f}   ({error[0]:.4f}, {error[1]:.4f})")
