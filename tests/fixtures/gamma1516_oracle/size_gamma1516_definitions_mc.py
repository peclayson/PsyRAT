#!/usr/bin/env python3
"""numpy prototype of the Monte Carlo definition checks (R4 check A3), used for sizing.

WHAT THIS IS
------------
tests/helpers/PsyRATGamma1516Definitions.m estimates the universe-score variance, the
relative and absolute error variances, and the observed-scale components of analyses
15/16 by simulating the measurement procedure, with no closed form. MATLAB could not be
run while that file was written. This script is the same simulation design in numpy.
It was used for three things, and is kept so that they can be repeated:

  1. to confirm, by simulation, that the estimators are unbiased for the closed forms of
     the specification (documentation/gamma_dynamic_twofacet_derivation.md, sections 2
     to 5), which were evaluated here independently of the MATLAB oracle;
  2. to measure the standard deviation of one simulated block relative to its target,
     which fixes the number of blocks the MATLAB tests need for a given standard error;
  3. to confirm by simulation the detection probability that R4 states for check A3
     (40 replicates, critical value 5.0712 standard errors).

Since the review of 2026-11-19 it also reports, for every run, the two diagnostics on
which the MATLAB class decides whether a comparison is evaluable (the skewness of the
grand mean and the influence of the largest block), and a table of the realistic
planted defects with the number of blocks at which a simulation would detect each.

It is not a test and nothing reads its output. It uses numpy's generators, so its random
numbers differ from MATLAB's; only the design and the sizes carry over.

    python3 size_gamma1516_definitions_mc.py            # dry run of the test scenarios
    python3 size_gamma1516_definitions_mc.py --detect   # detection probability by simulation
    python3 size_gamma1516_definitions_mc.py --tails    # tail frequencies of the component statistic
"""

import argparse
import itertools
import json
import math
import os
import time

import numpy as np

BLOCKS = ("P", "O", "T", "PO", "PT", "OT")
SUPPORT = {"P": {"P"}, "O": {"O"}, "T": {"T"}, "PO": {"P", "O"}, "PT": {"P", "T"}, "OT": {"O", "T"}}
COMPONENTS = ("P", "O", "T", "PO", "PT", "OT", "POT")


# --------------------------------------------------------------------------------------
# Closed forms (specification sections 2 to 5), by the support-union sum
# --------------------------------------------------------------------------------------
def terms(z):
    return [z[0]] if len(z) == 1 else [z[0], z[1], z[0] * z[1]]


def predictor(intercept, slopes, z):
    t = terms(z)
    return [intercept[e] + sum(slopes[2 * k + e] * v for k, v in enumerate(t)) for e in range(2)]


def block_sd(p):
    return {"P": p["sd_id"][0:2], "O": p["sd_occ"], "T": p["sd_trl"],
            "PO": p["sd_oid"], "PT": p["sd_tid"], "OT": p["sd_to"]}


def block_rho(p):
    return {"P": p["cor_id"][0][1], "O": p["cor_o"], "T": p["cor_t"],
            "PO": p["cor_po"], "PT": p["cor_pt"], "OT": p["cor_ot"]}


def closed_components(p, z):
    sd, rho = block_sd(p), block_rho(p)
    alpha = predictor(p["b"], p["b_dim"], z)
    ell = predictor(p["b_sigma"], p["b_sigma_dim"], z)
    V = [sum(sd[A][e] ** 2 for A in BLOCKS) for e in range(2)]
    m = [math.exp(alpha[e] + V[e] / 2) for e in range(2)]

    def union_sum(c, scale):
        out = dict.fromkeys(COMPONENTS, 0.0)
        for r in range(1, 7):
            for J in itertools.combinations(BLOCKS, r):
                u = set().union(*(SUPPORT[A] for A in J))
                out["".join(ch for ch in "POT" if ch in u)] += scale * math.prod(math.expm1(c[A]) for A in J)
        return out

    var = [union_sum({A: sd[A][e] ** 2 for A in BLOCKS}, m[e] ** 2) for e in range(2)]
    cov = union_sum({A: rho[A] * sd[A][0] * sd[A][1] for A in BLOCKS}, m[0] * m[1])
    return alpha, ell, var, cov


def closed_targets(p, z, counts, nocc, scale_effect="population"):
    alpha, ell, var, cov = closed_components(p, z)
    if scale_effect == "population":
        Q = [math.exp(2 * ell[e] + 2 * p["sd_id"][2 + e] ** 2) for e in range(2)]
    else:
        Q = [math.exp(2 * (ell[e] + scale_effect[e])) for e in range(2)]
    n1, n2 = counts
    h = 1.0 / max(n1, n2)
    D = {
        "P": var[0]["P"] + var[1]["P"] - 2 * cov["P"],
        "O": (var[0]["O"] + var[1]["O"] - 2 * cov["O"]) / nocc,
        "PO": (var[0]["PO"] + var[1]["PO"] - 2 * cov["PO"]) / nocc,
        "T": var[0]["T"] / n1 + var[1]["T"] / n2 - 2 * h * cov["T"],
        "PT": var[0]["PT"] / n1 + var[1]["PT"] / n2 - 2 * h * cov["PT"],
        "OT": (var[0]["OT"] / n1 + var[1]["OT"] / n2 - 2 * h * cov["OT"]) / nocc,
        "E": ((var[0]["POT"] + Q[0]) / n1 + (var[1]["POT"] + Q[1]) / n2 - 2 * h * cov["POT"]) / nocc,
    }
    alloc = {
        "CE": (D["P"] + D["PO"], D["PT"] + D["E"], D["T"] + D["OT"]),
        "CS": (D["P"] + D["PT"], D["PO"] + D["E"], D["O"] + D["OT"]),
        "CES": (D["P"], D["PT"] + D["PO"] + D["E"], D["T"] + D["O"] + D["OT"]),
    }
    out = {k: {"universe": u, "relative": r, "absolute": r + x} for k, (u, r, x) in alloc.items()}
    contrast = {s: var[0][s] + var[1][s] - 2 * cov[s] for s in COMPONENTS}
    return out, contrast, Q


# --------------------------------------------------------------------------------------
# Simulation
# --------------------------------------------------------------------------------------
def gamma_draw(rng, shape):
    """Marsaglia and Tsang (2000) sampler, vectorized, as the MATLAB file implements it."""
    a = np.asarray(shape, dtype=float)
    flat = a.ravel()
    small = flat < 1
    aa = flat + small
    d = aa - 1.0 / 3.0
    c = 1.0 / np.sqrt(9.0 * d)
    g = np.zeros_like(flat)
    todo = np.arange(flat.size)
    while todo.size:
        x = rng.standard_normal(todo.size)
        u = rng.random(todo.size)
        dd = d[todo]
        v = (1.0 + c[todo] * x) ** 3
        ok = (v > 0) & (np.log(u) < 0.5 * x * x + dd - dd * v + dd * np.log(np.maximum(v, 1e-300)))
        g[todo[ok]] = dd[ok] * v[ok]
        todo = todo[~ok]
    if small.any():
        g[small] *= rng.random(int(small.sum())) ** (1.0 / flat[small])
    return g.reshape(a.shape)


def pair_factor(sd, rho):
    """Lower factor L with L L' = [[s1^2, rho s1 s2], [rho s1 s2, s2^2]]."""
    return np.array([[sd[0], 0.0], [rho * sd[1], sd[1] * math.sqrt(max(0.0, 1 - rho * rho))]])


def factor(S):
    """A matrix F with F F' = S: Cholesky, or the eigenvalue factor when S is singular."""
    try:
        return np.linalg.cholesky(S)
    except np.linalg.LinAlgError:
        w, V = np.linalg.eigh((S + S.T) / 2)
        return V * np.sqrt(np.maximum(w, 0.0))


def draw_pairs(rng, shape, sd, rho):
    z = rng.standard_normal(shape + (2,))
    L = pair_factor(sd, rho)
    return z @ L.T


def simulate_scores(rng, p, z, counts, nocc, kind, nb, persons, scale_effect):
    """Observed difference scores X[block, person, condition] for nb blocks."""
    sd, rho = block_sd(p), block_rho(p)
    alpha = predictor(p["b"], p["b_dim"], z)
    ell = predictor(p["b_sigma"], p["b_sigma_dim"], z)
    nmax = max(counts)
    fixed_o = kind == "CE"
    fixed_t = kind == "CS"
    so = 1 if fixed_o else 2
    st = 1 if fixed_t else 2
    # person block: two locations and two log-SD effects
    S = np.outer(p["sd_id"], p["sd_id"]) * np.array(p["cor_id"])
    person = rng.standard_normal((nb, persons, 4)) @ factor(S).T
    if scale_effect != "population":
        person[:, :, 2] = scale_effect[0]
        person[:, :, 3] = scale_effect[1]
    occ = draw_pairs(rng, (nb, so, nocc), sd["O"], rho["O"])
    trl = draw_pairs(rng, (nb, st, nmax), sd["T"], rho["T"])
    po = draw_pairs(rng, (nb, persons, so, nocc), sd["PO"], rho["PO"])
    pt = draw_pairs(rng, (nb, persons, st, nmax), sd["PT"], rho["PT"])
    ot = draw_pairs(rng, (nb, 2, nocc, nmax), sd["OT"], rho["OT"])
    X = np.zeros((nb, persons, 2))
    for cond in range(2):
        io = 0 if fixed_o else cond
        it = 0 if fixed_t else cond
        for e in range(2):
            n = counts[e]
            logmu = (alpha[e] + person[:, :, None, None, e]
                     + occ[:, None, io, :, None, e] + trl[:, None, it, None, :n, e]
                     + po[:, :, io, :, None, e] + pt[:, :, it, None, :n, e]
                     + ot[:, None, cond, :, :n, e])
            mu = np.exp(logmu)
            sigma = np.exp(ell[e] + person[:, :, None, None, 2 + e])
            y = gamma_draw(rng, (mu / sigma) ** 2) * (sigma ** 2 / mu)
            X[:, :, cond] += (1 if e == 0 else -1) * y.mean(axis=(2, 3))
    return X


def coefficient_block_estimates(X):
    """Per-block unbiased estimates of universe, relative and absolute error variance."""
    d = X[:, :, 0] - X[:, :, 1]
    absolute = (d ** 2).mean(axis=1) / 2
    relative = d.var(axis=1, ddof=1) / 2
    xa = X[:, :, 0] - X[:, :, 0].mean(axis=1, keepdims=True)
    xb = X[:, :, 1] - X[:, :, 1].mean(axis=1, keepdims=True)
    universe = (xa * xb).sum(axis=1) / (X.shape[1] - 1)
    return universe, relative, absolute


def simulate_components(rng, p, z, nb):
    """Per-block estimates of the seven contrast components and two observation variances."""
    sd, rho = block_sd(p), block_rho(p)
    alpha = predictor(p["b"], p["b_dim"], z)
    ell = predictor(p["b_sigma"], p["b_sigma_dim"], z)
    S = np.outer(p["sd_id"], p["sd_id"]) * np.array(p["cor_id"])
    person = rng.standard_normal((nb, 2, 4)) @ factor(S).T
    occ = draw_pairs(rng, (nb, 2), sd["O"], rho["O"])
    trl = draw_pairs(rng, (nb, 2), sd["T"], rho["T"])
    po = draw_pairs(rng, (nb, 2, 2), sd["PO"], rho["PO"])
    pt = draw_pairs(rng, (nb, 2, 2), sd["PT"], rho["PT"])
    ot = draw_pairs(rng, (nb, 2, 2), sd["OT"], rho["OT"])
    mu = [np.exp(alpha[e] + person[:, :, None, None, e] + occ[:, None, :, None, e]
                 + trl[:, None, None, :, e] + po[:, :, :, None, e] + pt[:, :, None, :, e]
                 + ot[:, None, :, :, e]) for e in range(2)]
    axes = {"P": 1, "O": 2, "T": 3}

    def contrast(M, name):
        """Iterated first differences over the facets in `name`; one column per level
        combination of the remaining facets."""
        D = M
        for ch in name:
            D = np.diff(D, axis=axes[ch])
        return D.reshape(nb, -1)

    def pair_product(A, B):
        """Product of contrast A at one level combination with contrast B at the
        complementary one, symmetrized (columns 0,3 and 1,2 are complementary)."""
        k = A.shape[1]
        if k == 1:
            return A[:, 0] * B[:, 0]
        if k == 2:
            return (A[:, 0] * B[:, 1] + A[:, 1] * B[:, 0]) / 2
        return (A[:, 0] * B[:, 3] + A[:, 3] * B[:, 0] + A[:, 1] * B[:, 2] + A[:, 2] * B[:, 1]) / 4

    est = {}
    event = {}
    for name in COMPONENTS:
        L1, L2 = contrast(mu[0], name), contrast(mu[1], name)
        scale = 2 ** len(name)
        k11, k22, k12 = (pair_product(L1, L1) / scale, pair_product(L2, L2) / scale,
                         pair_product(L1, L2) / scale)
        event[name] = (k11, k22, k12)
        est[name] = k11 + k22 - 2 * k12                 # component of mu_1 - mu_2
    simulate_components.last_event_estimates = event
    Q = []
    for e in range(2):
        # one cell per person (first occasion, first trial level), two draws at it
        sigma = np.exp(ell[e] + person[:, :, 2 + e])
        cell_mean = mu[e][:, :, 0, 0]
        shape = (cell_mean / sigma) ** 2
        y1 = gamma_draw(rng, shape) * (sigma ** 2 / cell_mean)
        y2 = gamma_draw(rng, shape) * (sigma ** 2 / cell_mean)
        Q.append(((y1 - y2) ** 2 / 2).mean(axis=1))
    return est, Q


def replicate_summary(values, reps):
    v = values[: (len(values) // reps) * reps].reshape(reps, -1).mean(axis=1)
    return v.mean(), v.std(ddof=1) / math.sqrt(reps), values.std(ddof=1)


# --------------------------------------------------------------------------------------
# Scenarios of tests/TestGamma1516Oracle.m (same parameter sets, designs, and sizes)
# --------------------------------------------------------------------------------------
CRIT = 5.199248          # t(39), family level 0.001 over 150 comparisons
REPS = 40
COMPONENT_BLOCKS = 80000  # blocks per replicate of a component run
NCP_99 = 7.875931        # noncentrality at which t(39) exceeds CRIT with probability 0.99 (R, uniroot on pt)
G_LIMIT = 0.02           # limits of PsyRATGamma1516Definitions.evaluabilityLimits
INFLUENCE_LIMIT = 0.25


def diagnostics(x):
    """Skewness of the grand mean and influence of the largest block, as the MATLAB class reports them."""
    n = x.size
    m = x.mean()
    sd = x.std(ddof=1)
    if sd == 0:
        return 0.0, 0.0
    z = (x - m) / sd
    return float((z ** 3).mean()) / math.sqrt(n), float(np.abs(z).max()) / math.sqrt(n)


def component_run(rng, p, z, nb, chunk=400000):
    """Component estimates of nb blocks, simulated in chunks."""
    diff = {c: [] for c in COMPONENTS}
    parts = {c: ([], [], []) for c in COMPONENTS}
    Q = ([], [])
    done = 0
    while done < nb:
        n = min(chunk, nb - done)
        est, Qhat = simulate_components(rng, p, z, n)
        event = simulate_components.last_event_estimates
        for c in COMPONENTS:
            diff[c].append(est[c])
            for i in range(3):
                parts[c][i].append(event[c][i])
        for e in range(2):
            Q[e].append(Qhat[e])
        done += n
    return ({c: np.concatenate(v) for c, v in diff.items()},
            {c: tuple(np.concatenate(v) for v in t) for c, t in parts.items()},
            [np.concatenate(v) for v in Q])


def load_cases():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "gamma1516_oracle_reference.json"), "r", encoding="utf-8") as f:
        return {c["name"]: c["params"] for c in json.load(f)["cases"]}


def scenarios():
    c = load_cases()
    noise = {"b": [math.log(8), math.log(6)], "b_dim": [0, 0], "b_sigma": [math.log(1.8), math.log(1.4)],
             "b_sigma_dim": [0, 0], "sd_id": [0, 0, 0.2, 0.3],
             "cor_id": [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)],
             "sd_occ": [0, 0], "sd_trl": [0, 0], "sd_oid": [0, 0], "sd_tid": [0, 0], "sd_to": [0, 0],
             "cor_o": 0, "cor_t": 0, "cor_po": 0, "cor_pt": 0, "cor_ot": 0}
    # name: (params, z, counts, occasions, blocks per replicate, scale effect, kinds)
    return {
        "A": (c["distinct_blocks_one_moderator"], [0.7], (4, 6), 2, 10000, "population", ("CE", "CS", "CES")),
        "B": (c["distinct_blocks_two_moderators"], [0.8, -0.6], (5, 3), 3, 5000, "population", ("CE", "CS", "CES")),
        "C": (c["realistic_prior_medians"], [0.0], (6, 6), 1, 5000, "population", ("CE", "CS", "CES")),
        "participant": (c["distinct_blocks_one_moderator"], [-1.1], (6, 9), 2, 5000, [0.15, -0.25], ("CES",)),
        "typical": (c["distinct_blocks_one_moderator"], [0.7], (4, 6), 2, 5000, [0.0, 0.0], ("CES",)),
        "onepercent": (c["realistic_prior_medians"], [0.0], (3, 2), 1, 40000, "population", ("CES",)),
        "noise": (noise, [0.0], (3, 5), 2, 5000, "population", ("CES",)),
    }


def chunked_scores(rng, p, z, counts, nocc, kind, nb, persons, scale_effect, chunk=20000):
    out = []
    done = 0
    while done < nb:
        n = min(chunk, nb - done)
        X = simulate_scores(rng, p, z, counts, nocc, kind, n, persons, scale_effect)
        out.append(np.column_stack(coefficient_block_estimates(X)))
        done += n
    return np.vstack(out)


def sizing(persons):
    """Dry run of the Monte Carlo tests with numpy random numbers.

    Prints, for every comparison of the test file, the closed form, the Monte Carlo
    mean, the statistic (closed form minus mean, in standard errors), the standard error
    relative to the target, and the standard deviation of one block relative to the
    target; then the statistics of the deliberately wrong oracles.
    """
    rng = np.random.default_rng(20261119)
    keys = ("universe", "relative", "absolute")
    store = {}
    worst = 0.0
    worst_g = 0.0
    worst_influence = 0.0
    t_start = time.time()
    for name, (p, z, counts, nocc, per_rep, scale, kinds) in scenarios().items():
        nb = per_rep * REPS
        if min(p["sd_id"][:2]) > 0:
            closed, contrast, Q = closed_targets(p, z, counts, nocc, scale)
        else:   # pure-noise check: stated from the parameterization alone
            ell = predictor(p["b_sigma"], p["b_sigma_dim"], z)
            Qn = [math.exp(2 * ell[e] + 2 * p["sd_id"][2 + e] ** 2) for e in range(2)]
            err = (Qn[0] / counts[0] + Qn[1] / counts[1]) / nocc
            closed = {"CES": {"universe": 0.0, "relative": err, "absolute": err}}
        print("\nscenario {}: counts {}, occasions {}, {} blocks".format(name, counts, nocc, nb))
        for kind in kinds:
            est = chunked_scores(rng, p, z, counts, nocc, kind, nb, persons, scale)
            for i, key in enumerate(keys):
                mean, se, sd1 = replicate_summary(est[:, i], REPS)
                target = closed[kind][key]
                stat = (target - mean) / se
                worst = max(worst, abs(stat))
                store[(name, kind, key)] = (mean, se)
                ref = target if target else closed[kind]["absolute"]
                g, influence = diagnostics(est[:, i])
                worst_g, worst_influence = max(worst_g, abs(g)), max(worst_influence, influence)
                print("  {:3s} {:9s} closed {:.6g} mc {:.6g} statistic {:+.2f} relSE {:.4%} one-block relSD {:.2f} "
                      "g {:+.4f} influence {:.3f}".format(
                          kind, key, target, mean, stat, se / ref, sd1 / ref, g, influence))
        if name in ("A", "B", "C"):
            est, event, Qhat = component_run(rng, p, z, COMPONENT_BLOCKS * REPS)
            _, _, cvar, ccov = closed_components(p, z)
            print("  components: {} blocks".format(COMPONENT_BLOCKS * REPS))
            for comp in COMPONENTS:
                rows = (("difference", est[comp], contrast[comp]), ("event 1", event[comp][0], cvar[0][comp]),
                        ("event 2", event[comp][1], cvar[1][comp]), ("covariance", event[comp][2], ccov[comp]))
                for label, values, target in rows:
                    mean, se, sd1 = replicate_summary(values, REPS)
                    stat = (target - mean) / se
                    worst = max(worst, abs(stat))
                    g, influence = diagnostics(values)
                    worst_g, worst_influence = max(worst_g, abs(g)), max(worst_influence, influence)
                    print("  {:10s} component {:3s} closed {:.6g} mc {:.6g} statistic {:+.2f} g {:+.4f} influence {:.3f}".format(
                        label, comp, target, mean, stat, g, influence))
            for e in range(2):
                mean, se, sd1 = replicate_summary(Qhat[e], REPS)
                stat = (Q[e] - mean) / se
                worst = max(worst, abs(stat))
                store[(name, "Q", e)] = (mean, se)
                g, influence = diagnostics(Qhat[e])
                worst_g, worst_influence = max(worst_g, abs(g)), max(worst_influence, influence)
                print("  observation variance {} closed {:.6g} mc {:.6g} statistic {:+.2f} relSE {:.4%} g {:+.4f} influence {:.3f}".format(
                    e + 1, Q[e], mean, stat, se / Q[e], g, influence))
    print("\nlargest |statistic| of a correct quantity: {:.2f} (critical value {:.4f})".format(worst, CRIT))
    print("largest |g| {:.4f} (limit {:.2f}); largest influence {:.3f} (limit {:.2f})".format(
        worst_g, G_LIMIT, worst_influence, INFLUENCE_LIMIT))
    print("elapsed {:.1f} s".format(time.time() - t_start))

    # ---- deliberately wrong oracles -------------------------------------------------
    sc = scenarios()
    p, z, counts, nocc = sc["A"][0], sc["A"][1], sc["A"][2], sc["A"][3]
    closed, _, Q = closed_targets(p, z, counts, nocc)
    alpha, ell, var, cov = closed_components(p, z)
    h = 1.0 / max(counts)

    def stat(value, key):
        mean, se = store[key]
        return (value - mean) / se

    print("\nwrong oracles (|statistic| must exceed {:.4f}):".format(CRIT))
    print("  allocation swap: consistency universe {:+.1f}, relative {:+.1f}; stability universe {:+.1f}, relative {:+.1f}".format(
        stat(closed["CS"]["universe"], ("A", "CE", "universe")), stat(closed["CS"]["relative"], ("A", "CE", "relative")),
        stat(closed["CE"]["universe"], ("A", "CS", "universe")), stat(closed["CE"]["relative"], ("A", "CS", "relative"))))
    print("  dropped trial covariance: consistency absolute {:+.1f}".format(
        stat(closed["CE"]["absolute"] + 2 * h * cov["T"], ("A", "CE", "absolute"))))
    print("  dropped person-by-trial covariance: consistency relative {:+.1f}".format(
        stat(closed["CE"]["relative"] + 2 * h * cov["PT"], ("A", "CE", "relative"))))
    Qt = [math.exp(2 * ell[e]) for e in range(2)]
    shift = ((Qt[0] - Q[0]) / counts[0] + (Qt[1] - Q[1]) / counts[1]) / nocc
    print("  omitted scale SD: observation variances {:+.1f}, {:+.1f}; consistency relative {:+.1f}".format(
        stat(Qt[0], ("A", "Q", 0)), stat(Qt[1], ("A", "Q", 1)),
        stat(closed["CE"]["relative"] + shift, ("A", "CE", "relative"))))
    pp, pz = sc["participant"][0], sc["participant"][1]
    wrong, _, _ = closed_targets(pp, pz, (7, 10), 2, sc["participant"][5])
    print("  mean trial count: participant relative {:+.1f}, absolute {:+.1f}".format(
        stat(wrong["CES"]["relative"], ("participant", "CES", "relative")),
        stat(wrong["CES"]["absolute"], ("participant", "CES", "absolute"))))
    op = sc["onepercent"]
    right, _, _ = closed_targets(op[0], op[1], op[2], op[3])
    mean, se = store[("onepercent", "CES", "absolute")]
    print("  one percent: absolute error variance {:+.1f} (relative SE {:.4%})".format(
        stat(1.01 * right["CES"]["absolute"], ("onepercent", "CES", "absolute")), se / right["CES"]["absolute"]))

    # ---- realistic defects: size of the shift, and the blocks a Monte Carlo check needs ----
    # Each row: the defect, the target it moves most, the wrong closed form. The statistic
    # is at this run's standard error (scenario A, 400,000 blocks); "blocks for 0.99" scales
    # that run to the noncentrality NCP_99 at which rejection has probability 0.99.
    n1, n2 = counts
    h_harm = (n1 + n2) / (2.0 * n1 * n2)
    dh = h_harm - h
    remainder = (var[0]["POT"] / n1 + var[1]["POT"] / n2) / nocc
    rows = [
        ("harmonic-mean multiplier", "CE", "relative", -2 * dh * (cov["PT"] + cov["POT"] / nocc)),
        ("harmonic-mean multiplier", "CES", "relative", -2 * dh * (cov["PT"] + cov["POT"] / nocc)),
        ("harmonic-mean multiplier", "CE", "absolute",
         -2 * dh * (cov["PT"] + cov["POT"] / nocc + cov["T"] + cov["OT"] / nocc)),
        ("remainder omitted from the residual", "CE", "relative", -remainder),
        ("remainder omitted from the residual", "CS", "relative", -remainder),
        ("trial-by-occasion covariance dropped", "CE", "absolute", 2 * h * cov["OT"] / nocc),
        ("highest-order covariance dropped", "CE", "relative", 2 * h * cov["POT"] / nocc),
        ("occasion divisor applied twice", "CE", "universe",
         -(var[0]["PO"] + var[1]["PO"] - 2 * cov["PO"]) / nocc * (1 - 1.0 / nocc)),
    ]
    total = scenarios()["A"][4] * REPS
    print("\nrealistic defects at scenario A ({} blocks):".format(total))
    for label, kind, key, shift in rows:
        target = closed[kind][key]
        mean, se = store[("A", kind, key)]
        zscore = shift / se
        needed = total * (NCP_99 / abs(zscore)) ** 2
        print("  {:38s} {:3s} {:9s} shift {:+.3%}  {:+6.1f} SE here  blocks for 0.99: {:.3g}".format(
            label, kind, key, shift / target, zscore, needed))


def detection(trials=400000):
    """P(|oracle - mean| > 5.0712 SE) for 40 normal replicates and a planted error."""
    rng = np.random.default_rng(7)
    crit, reps = 5.0712, 40
    for error, bound in ((0.01, 0.0015), (0.0075, 0.0015), (0.005, 0.0015), (0.01, 0.0010), (0.0, 0.0015)):
        # replicate means: N(1, (bound*sqrt(40))^2), so that the SE of their mean is `bound`
        x = 1 + bound * math.sqrt(reps) * rng.standard_normal((trials, reps))
        t = (1 + error - x.mean(axis=1)) / (x.std(axis=1, ddof=1) / math.sqrt(reps))
        print("planted error {:.2%}, SE {:.2%} of target: detected with probability {:.4f}".format(
            error, bound, np.mean(np.abs(t) > crit)))


def tails(runs=300, per_rep=10000):
    """Distribution of the component statistic for a correct closed form.

    Repeats the component run of scenario A (40 replicates of per_rep blocks) `runs`
    times and reports how often |statistic| exceeds 3 and 4 over the 28 mean-component
    comparisons of each run (event 1, event 2, covariance, difference; seven supports).
    The reference frequencies are those of a t distribution with 39 degrees of freedom.
    This is the check behind the statement that the product estimators, although
    skewed, do not give heavier tails than the t reference at this replicate size. It
    takes about two minutes.
    """
    global gamma_draw
    sc = scenarios()
    p, z = sc["A"][0], sc["A"][1]
    alpha, ell, var, cov = closed_components(p, z)
    rng = np.random.default_rng(5)
    original = gamma_draw
    gamma_draw = lambda rng_, shape: np.ones_like(shape)   # observation draws are not studied here
    try:
        stats = []
        for _ in range(runs):
            est, _ = simulate_components(rng, p, z, per_rep * REPS)
            ev = simulate_components.last_event_estimates
            for comp in COMPONENTS:
                targets = (var[0][comp], var[1][comp], cov[comp],
                           var[0][comp] + var[1][comp] - 2 * cov[comp])
                for values, target in zip((ev[comp][0], ev[comp][1], ev[comp][2], est[comp]), targets):
                    mean, se, _ = replicate_summary(values, REPS)
                    stats.append((target - mean) / se)
    finally:
        gamma_draw = original
    a = np.abs(np.array(stats))
    print("{} comparisons: |t| > 3 in {:.4f} (t39: 0.0047), |t| > 4 in {:.5f} (t39: 0.00028), largest {:.2f}".format(
        a.size, np.mean(a > 3), np.mean(a > 4), a.max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--detect", action="store_true")
    parser.add_argument("--tails", action="store_true")
    parser.add_argument("--persons", type=int, default=2)
    args = parser.parse_args()
    if args.detect:
        detection()
    elif args.tails:
        tails()
    else:
        sizing(args.persons)
