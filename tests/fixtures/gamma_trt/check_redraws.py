#!/usr/bin/env python3
"""Are the intercepts, slopes and effects that a cell-coordinate program reports drawn correctly?

The programs sample cell totals. They redraw the intercepts in generated quantities and compute
the slopes and the mean log dispersions from sampled coordinates. The program of analyses 15 and
16 (g1516) also redraws the occasion effects r_occ and the person effects r_id. The report reads
all of them.
At fixed hyperparameters the coordinates u are Gaussian with a precision measured from the
compiled log prior, the predictor is eta = eta0 + J u, and the redraw is b = b0 + G u + noise.
The joint distribution of (b, eta) must be the one in the model definition, where b = C c and
eta = A c + constant for the coefficients c of the source program (intercepts, slopes, z_*):
  1. cov(b, eta) = G S J'  equals  C D A'                (exact, no Monte Carlo error)
  2. cov(b)      = G S G' + cov(noise)  equals  C D C'   (z over 20,000 redraws)
  3. mean(b)     = b0 + G E[u]          equals  prior mean  (z)
with S the coordinate covariance and D the prior variances of c. A is the source program's map.
G is exact because two runs with the same seed draw the same noise. The reported correlations cor_*
must be those of the factors L_* (exact).

usage: check_redraws.py NAME BUILDDIR WORKDIR OUT.json     (names and folders as in check_equivalence.py)
"""
import json
import sys

import numpy as np

from check_equivalence import (DISP0, DISPSD, DISPSLOPESD, DYNAMIC, FACETS, KINDS, MEANSD, MU0, NAME, OUT, PAIRED, Q, SLOPESD, WORK,
                               call, dense, design, entries, hyper, log_prob, read_csv, shapes_of, source_map, to_json, BIN)

DRAWS = 20000
LIMIT = 5.0 if DYNAMIC else 4.5         # g1516 has about 5,000 z values, so 5 is passed by chance in about 3 of 1,000 runs
report = {"model": NAME, "draws": DRAWS, "cases": []}
for kind in KINDS:
    d, event = design(kind)
    data = f"{WORK}/{kind}.data.json"; to_json(d, data)
    P, I, O = d["NSUB"], d["NTRL"], d["NOCC"]
    template = f"{WORK}/{kind}.template.csv"
    call([f"{BIN}/{NAME}_cc_probe", "sample", "num_warmup=0", "num_samples=1", "adapt", "engaged=0", "random", "seed=1",
          "init=0.1", "data", f"file={data}", "output", f"file={template}", "sig_figs=18"])
    head, one = read_csv(template)
    col = {h: j for j, h in enumerate(head)}
    scale = {f: np.array([one[0][col[f"sd_{f}.{j+1}"]] / one[0][col[f"sd_{f}_unit.{j+1}"]]
                          for j in range(Q if f == "id" else 2)]) for f in ("id",) + FACETS}
    shapes = shapes_of(d)
    dim = sum(int(np.prod(s)) for _, s in shapes)

    def params(t, u):
        p, at = {}, 0
        for name, s in shapes:
            size = int(np.prod(s)); p[name] = u[at:at + size].reshape(s, order="F"); at += size
        for f in ("id",) + FACETS:
            p[f"sd_{f}_unit"] = t["sd_" + f] / scale[f]; p["L_" + f] = t["L_" + f]
        for key in ("rho_e", "b_nu", "b_nu_dim"):
            if key in t: p[key] = t[key]
        return p

    def redraw(rows, tag, seed):
        comments = [l.replace("num_samples = 1\n", f"num_samples = {len(rows)}\n")
                    for l in open(template) if l.startswith("#")]
        path, out = f"{WORK}/{tag}.fit.csv", f"{WORK}/{tag}.gq.csv"
        with open(path, "w") as fh:
            fh.writelines(comments); fh.write(",".join(head) + "\n")
            last, text = None, None
            for p in rows:
                if p is not last:
                    row = one[0].copy()
                    for name, v in p.items():
                        v = np.asarray(v, float)
                        for ix in np.ndindex(v.shape):
                            row[col[".".join([name] + [str(i + 1) for i in ix])]] = v[ix]
                    last, text = p, ",".join(repr(float(v)) for v in row) + "\n"
                fh.write(text)
        call([f"{BIN}/{NAME}_cc_probe", "generate_quantities", f"fitted_params={path}", "random", f"seed={seed}",
              "data", f"file={data}", "output", f"file={out}", "sig_figs=18"])
        h, v = read_csv(out); g = {c: j for j, c in enumerate(h)}
        assert len(v) == len(rows)
        b = v[:, [g[l] for l in label]]
        n = d["NOBS"]
        e1, e2 = (v[:, [g[f"probe_eta{e}.{j+1}"] for j in range(n)]] for e in (1, 2))
        eta = np.hstack([e1, e2]) if PAIRED else np.where(event == 0, e1, e2)
        if Q == 4:
            eta = np.hstack([eta] + [v[:, [g[f"probe_person.{i+1}.{j}"] for i in range(P)]] for j in (3, 4)])
        return b, eta, dict(zip(h, v[0]))

    for k in range(3):
        kdim = d.get("KDIM", 1)
        t = hyper(kdim)
        A, names = source_map(d, event, t)
        # Prior variances of the coefficients c, and the reported quantities as rows of C with their prior means.
        spread = dict(b=MEANSD, b_dim=SLOPESD, b_disp=DISPSD, b_sigma_dim=DISPSLOPESD)
        D = np.array([spread.get(nm, 1.0) ** 2 for nm, _ in names])
        place = {name: j for j, name in enumerate(names)}
        label, rows, m0 = [], [], []

        def reported(text, parts, mean=0.0):
            row = np.zeros(len(names))
            for name, weight in parts: row[place[name]] = weight
            label.append(text); rows.append(row); m0.append(mean)
        for nm, j in names:
            if nm == "b": reported(f"b.{j+1}", [((nm, j), 1)], MU0[j])
            if nm == "b_disp": reported(f"probe_b_disp.{j+1}", [((nm, j), 1)], DISP0[j])
            if nm == "b_dim" and not DYNAMIC: reported(f"probe_b_dim.{j % kdim + 1}.{j // kdim + 1}", [((nm, j), 1)])
            if nm in ("b_dim", "b_sigma_dim") and DYNAMIC: reported(f"{nm}.{j+1}", [((nm, j), 1)])
        if DYNAMIC:
            for text, z, q, levels in (("r_occ", "occ", 2, O), ("r_id", "id", 4, P)):
                F = np.diag(t["sd_" + z]) @ t["L_" + z]
                for level in range(levels):
                    for c in range(q):
                        reported(f"{text}.{level+1}.{c+1}", [(("z_" + z, level * q + j), F[c, j]) for j in range(q)])
        C, m0 = np.array(rows), np.array(m0)
        V = C * D @ C.T
        sd = np.sqrt(np.diag(V))
        # Precision and centre of the coordinates from the compiled log prior.
        zero = np.zeros(dim)
        base = params(t, zero)
        _, g0, cols = log_prob(f"{NAME}_cc_prior", base, data, f"{kind}{k}.u0")
        where = [cols.index(c) for c in entries(shapes, "g_" if "g_w_pop.1" in cols else "")]
        H, points = np.empty((dim, dim)), []
        for j in range(dim):
            step = zero.copy(); step[j] = 17.3
            points.append(params(t, step))
            H[:, j] = g0[where] - log_prob(f"{NAME}_cc_prior", points[-1], data, f"{kind}{k}.u")[1][where]
        H = (H + H.T) / 2
        S = np.linalg.inv(H)
        centre = S @ g0[where]
        b_base, eta_base, first = redraw([base] * dim, f"{kind}{k}.base", 900 + k)      # same seed, so the
        b_step, eta_step, _ = redraw(points, f"{kind}{k}.step", 900 + k)                 # noise cancels exactly
        G, J = (b_step - b_base).T, (eta_step - eta_base).T
        noise, _, _ = redraw([base] * DRAWS, f"{kind}{k}.noise", 7000 + k)
        cor_error = 0.0
        for f, short in dict(id="p", trl="t", occ="o", tid="pt", oid="po", to="ot").items():
            R = t["L_" + f] @ t["L_" + f].T                  # the correlation matrix, and the two events' means in it
            cor_error = max(cor_error, abs(first[f"cor_{short}"] - R[0, 1]),
                            *(abs(first[f"cor_{f}.{a+1}.{c+1}"] - R[a, c]) for a, c in np.ndindex(R.shape)))
        N = np.cov(noise.T)
        _, K = dense(d, event, t)
        cross, exact = G @ S @ J.T, C * D @ A.T
        cross_err = np.abs((cross - exact) / np.sqrt(np.outer(sd ** 2, np.diag(K)))).max()
        total, dn = G @ S @ G.T + N, np.diag(N)
        noisy = dn > 1e-20                       # redrawn; the others are functions of the coordinates
        both = np.outer(noisy, noisy)
        z_cov = np.where(both, (total - V) / np.sqrt((np.outer(dn, dn) + N ** 2) / DRAWS + ~both), 0)
        z_mean = np.where(noisy, (noise.mean(axis=0) + G @ centre - m0) / np.sqrt(dn / DRAWS + ~noisy), 0)
        exact_error = max(
            float(np.abs(np.where(both, 0, total - V) / np.outer(sd, sd)).max()),
            float(np.abs(np.where(noisy, 0, noise.mean(axis=0) + G @ centre - m0) / sd).max()))
        report["cases"].append(dict(design=kind, case=k, labels=label, cross_covariance_error=float(cross_err),
                                    max_abs_z_cov=float(np.abs(z_cov).max()),
                                    max_abs_z_mean=float(np.abs(z_mean).max()), exact_error=exact_error,
                                    correlation_error=float(cor_error),
                                    noise_share=(dn / sd ** 2).tolist()))
worst = {k: max(c[k] for c in report["cases"])
         for k in ("cross_covariance_error", "max_abs_z_cov", "max_abs_z_mean", "exact_error", "correlation_error")}
report.update(worst)
report["pass"] = bool(worst["cross_covariance_error"] < 1e-6 and worst["max_abs_z_cov"] < LIMIT
                      and worst["max_abs_z_mean"] < LIMIT and worst["exact_error"] < 1e-6
                      and worst["correlation_error"] < 1e-9)
json.dump(report, open(OUT, "w"), indent=1)
print(NAME, "PASS" if report["pass"] else "FAIL", json.dumps(worst), f"over {len(report['cases'])} cases")
sys.exit(0 if report["pass"] else 1)
