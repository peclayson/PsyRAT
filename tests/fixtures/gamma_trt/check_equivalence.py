#!/usr/bin/env python3
"""Do the cell-coordinate programs describe the same model as the source programs?

The two programs sample different coordinates, so their log densities cannot be
compared point by point. What decides the posterior is (1) the prior of the linear
predictor given the hyperparameters, (2) the prior of the hyperparameters, and
(3) the likelihood given the predictor. This script tests all three on the
COMPILED programs.

  Test 1, predictor prior. At fixed hyperparameters t the new program's log prior is
    quadratic in its sampled coordinates u, and the predictor eta is linear in u.
    So the implied prior of eta is Gaussian. Its mean and covariance are measured
    (gradients for the precision of u, generated quantities for eta) and compared
    with a dense covariance written here from the model definition. That eta is linear
    and the log prior quadratic in u is tested at a random u.
  Test 2, hyperparameter prior. Integrating u out of the new program, and the
    standardized effects out of the source program, must leave the same function
    of t up to one constant. The difference is computed at several t; it must not
    vary. An error in a Jacobian or a normalizing term fails here.
  Test 3, likelihood. For a random u, effects of the source program are solved for
    that give the same eta. Full minus prior-only log density must then agree. The
    program of analyses 15 and 16 also reports this value, in total and by event.
  Test 4, layout of the data. The new program relies on level numbers and moderators
    that are laid out in one way. It must stop with its message on data that are not.

The dense covariance uses only the design indices and the definition
  eta_e = a_e + x*b_e + P + T + O + PT + PO + TO
and shares no code with either program. Runs with numpy only.

"Source program" is the received program of the stage psyrat_gamma_trt_cellcoord, "new
program" the golden that it returns. make_variants.py writes and compiles the variants.

usage: check_equivalence.py NAME BUILDDIR WORKDIR OUT.json [--seed N]
  NAME is g10u, g10n, g10p, g10f, g18 or g1516 (see README.md). A suffix marks another program for
  the same model, the threaded one (g18t) or one with a deliberate error (g18m1): its NAME_cc,
  NAME_cc_prior and NAME_cc_probe are compared with MODEL_src and MODEL_src_prior in the same
  folder. Prints PASS or FAIL.
"""
import csv
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

NAME, BIN, WORK, OUT = sys.argv[1:5]
MODEL = re.match(r"g1516|g10u|g10n|g10p|g10f|g18", NAME).group(0)
SEED = int(sys.argv[sys.argv.index("--seed") + 1]) if "--seed" in sys.argv else 20261222
os.makedirs(WORK, exist_ok=True)
os.environ.setdefault("STAN_NUM_THREADS", "4")      # read by the threaded programs only
rng = np.random.default_rng(SEED)
PAIRED = MODEL not in ("g10u", "g10n", "g1516")
Q = 4 if MODEL in ("g10u", "g10n", "g10p", "g1516") else 2
HASX = MODEL in ("g18", "g1516")
DYNAMIC = MODEL == "g1516"      # slopes of the log residual SDs, prior centers as data, moderators event by event
FACETS = ("trl", "occ", "tid", "oid", "to")
# Designs: three ordinary ones, then the smallest ones the source programs accept. The last three exist
# with moderators only: a moderator without variation (constant, or zero for everyone), and two moderators
# with their product. All other designs with moderators have one.
SIZE = dict(full=(5, 4, 3), holes=(6, 5, 2), unequal=(5, 6, 3), onetrial=(5, 1, 3), oneocc=(5, 4, 1),
            oneperson=(1, 4, 3), constantx=(5, 4, 2), zerox=(5, 4, 2), productx=(5, 4, 3))
KINDS = [k for k in SIZE if HASX or not k.endswith("x")]


def prior(name):
    """Center of each event and SD of one intercept prior, read from the source program."""
    text = open(f"{BIN}/{MODEL}_src.stan").read()
    center, sd = re.search(rf"^{name} ~ normal\((\[.*\]'|[^,]*), (.*)\);$", text, re.M).groups()
    return np.array([float(v) for v in center.strip("[]'").split(",")]) * np.ones(2), float(sd)


def prior_sd(name):
    """SD of the normal prior of a coefficient, read from the source program."""
    text = open(f"{BIN}/{MODEL}_src.stan").read()
    return float(re.search(rf"^(?:to_vector\()?{name}\)? ~ normal\(.*,\s*([0-9.eE+-]+)\);$", text, re.M).group(1))


DISP = "b_sigma" if MODEL in ("g10u", "g1516") else "b_nu"
if DYNAMIC:                     # the centers are data: one per event, unequal, so that a mixed-up event cannot pass
    MU0, DISP0 = np.array([1.91, 1.07]), np.array([0.83, -0.12])
else:
    MU0, DISP0 = prior("b")[0], prior(DISP)[0]
MEANSD, DISPSD = prior_sd("b"), prior_sd(DISP)
SLOPESD = prior_sd("b_dim") if HASX else None
DISPSLOPESD = prior_sd("b_sigma_dim") if DYNAMIC else None


# ------------------------------------------------------------------ small designs
def design(kind):
    """A small crossed design. 'full' has every cell; 'holes' drops scores; in 'unequal' the
    later trial levels occur in the first occasion only and, for unpaired data, event 2 has
    fewer trial levels and no score at all in the last occasion."""
    P, I, O = SIZE[kind]
    rows = [(p, i, o) for p in range(P) for i in range(I) for o in range(O)]
    if kind == "holes":
        # Unequal trial counts, and one participant without one of the occasions.
        drop = {(1, 4, 0), (1, 4, 1), (2, 3, 0), (3, 0, 1), (3, 1, 1), (4, 4, 1)}
        rows = [r for r in rows if r not in drop and not (r[0] == 5 and r[2] == 1)]
    if kind == "unequal":
        rows = [r for r in rows if r[1] < 4 or r[2] == 0]
    p, i, o = map(np.array, zip(*rows))

    def number(*keys):            # number the observed combinations 1..K
        table = {}
        return np.array([table.setdefault(k, len(table) + 1) for k in zip(*keys)])
    d = dict(NSUB=P, NTRL=I, NOCC=O, ID=p + 1, TRL=i + 1, OCC=o + 1,
             TID=number(p, i), OID=number(p, o), TO=number(i, o))
    n = len(p)
    y = rng.gamma(9.0, 5.5 / 9.0, size=(n, 2))          # ordinary positive scores
    if PAIRED:
        d.update(NOBS=n, meas1=y[:, 0], meas2=y[:, 1])
        event = None
    else:                                               # one row per score
        keep = np.ones(2 * n, bool)
        if kind == "holes":
            keep[[3, n + 7, n + 8]] = False             # unequal counts by event
        if kind == "unequal":
            keep[n:] = (i < 3) & (o < 2)                # event 2: three trials, two occasions
        rep = lambda v: np.concatenate([v, v])[keep]
        for k in ("ID", "TRL", "OCC"):
            d[k] = rep(d[k])
        d["TID"], d["OID"], d["TO"] = (number(d["ID"], d["TRL"]), number(d["ID"], d["OCC"]),
                                       number(d["TRL"], d["OCC"]))
        event = np.concatenate([np.zeros(n, int), np.ones(n, int)])[keep]
        e1 = (event == 0).astype(float)
        d.update(NOBS=int(keep.sum()), meas=np.concatenate([y[:, 0], y[:, 1]])[keep],
                 X=np.column_stack([e1, 1 - e1]), meas1=e1, meas2=1 - e1)
    d.update(NTID=int(d["TID"].max()), NOID=int(d["OID"].max()), NTO=int(d["TO"].max()))
    if HASX:
        x = np.round(rng.normal(size=P), 6)
        x = (x - x.mean()) / x.std(ddof=1) if P > 1 else np.array([0.7])
        if kind in ("constantx", "zerox"):
            x = np.full(P, 0.7 if kind == "constantx" else 0.0)
        X = x[:, None]
        if kind == "productx":
            x2 = np.round(rng.normal(size=P), 6)
            x2 = (x2 - x2.mean()) / x2.std(ddof=1)
            X = np.column_stack([x, x2, x * x2])
        X = X[d["ID"] - 1]
        if DYNAMIC:                                     # two columns per moderator, zero for the other event
            X = np.column_stack([X[:, h] * (event == e) for h in range(X.shape[1]) for e in (0, 1)])
            d.update(mu_prior_center=MU0, log_sigma_prior_center=DISP0)
        d.update(KDIM=X.shape[1], Xdim_vec=X.ravel(order="F"))                   # column by column
    d.update(grainsize=7, seq=np.arange(1, d["NOBS"] + 1))                       # read by the threaded programs only
    return d, event


def to_json(obj, path):
    conv = lambda v: v.tolist() if isinstance(v, np.ndarray) else v
    json.dump({k: conv(v) for k, v in obj.items()}, open(path, "w"))


# ------------------------------------------------------- CmdStan calls and readers
def call(args):
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(" ".join(args) + "\n" + r.stdout[-1500:] + r.stderr[-1500:])


def read_csv(path):
    rows = [r for r in csv.reader(l for l in open(path) if not l.startswith("#"))]
    return rows[0], np.array([[float(v) for v in r] for r in rows[1:]])


def log_prob(program, params, data, tag):
    """Log density with Jacobian, and its gradient on the unconstrained scale."""
    pj, out = f"{WORK}/{tag}.params.json", f"{WORK}/{tag}.lp.csv"
    to_json(params, pj)
    call([f"{BIN}/{program}", "log_prob", f"constrained_params={pj}", "jacobian=1",
          "data", f"file={data}", "output", f"file={out}", "sig_figs=18"])
    head, v = read_csv(out)
    return v[0, 0], v[0, 1:], head[1:]


# ------------------------------------------------------------------ hyperparameters
def corr_chol(k):
    a = rng.normal(size=(k, k + 2))
    s = a @ a.T
    s /= np.sqrt(np.outer(np.diag(s), np.diag(s)))
    return np.linalg.cholesky(s)


def hyper(kdim=1):
    """One set of hyperparameters, in natural units, over a wide range."""
    t = {"sd_id": np.concatenate([rng.uniform(.05, .7, 2), rng.uniform(.05, .6, 2)])[:Q],
         "L_id": corr_chol(Q)}
    for f in FACETS:
        t["sd_" + f] = np.exp(rng.uniform(np.log(.01), np.log(.8), 2))
        t["L_" + f] = corr_chol(2)
    if PAIRED:
        t["rho_e"] = rng.uniform(-.8, .8)
    if Q == 2:
        t["b_nu"] = rng.normal(DISP0, .4, 2)
        if HASX:
            t["b_nu_dim"] = rng.normal(0, .3, (kdim, 2))
    return t


def cov(t, f):
    s = np.diag(t["sd_" + f]) @ t["L_" + f]
    return s @ s.T


# ---------------------------------------------------- the model, from its definition
def rows_of(d, event):
    """Event and index vectors of every element of eta (paired data: event 1, then 2), and its moderators."""
    keys = ("ID", "TRL", "OCC", "TID", "OID", "TO")
    if PAIRED:
        e = np.repeat([0, 1], d["NOBS"])
        idx = {k: np.concatenate([d[k], d[k]]) for k in keys}
        x = np.vstack([d["Xdim_vec"].reshape((-1, d["KDIM"]), order="F")] * 2) if HASX else None
    else:
        e, idx, x = event, {k: d[k] for k in keys}, None
        if HASX:
            wide = d["Xdim_vec"].reshape((-1, d["KDIM"]), order="F")
            x = wide[:, 0::2] + wide[:, 1::2]
    return e, idx, x


def persons(d, x):
    """Moderators of the participants, from those of the scores."""
    return x[[int(np.argmax(d["ID"] == p + 1)) for p in range(d["NSUB"])]]


def dense(d, event, t):
    """Prior mean and covariance of (eta, person log-dispersion totals)."""
    e, idx, x = rows_of(d, event)
    ee = np.ix_(e, e)
    K = MEANSD ** 2 * (e[:, None] == e[None, :])                # intercepts
    if HASX:
        K = K + SLOPESD ** 2 * (e[:, None] == e[None, :]) * (x @ x.T)        # slopes
    for f, k in zip(("id",) + FACETS, ("ID", "TRL", "OCC", "TID", "OID", "TO")):
        S = cov(t, f)[:2, :2]
        K = K + S[ee] * (idx[k][:, None] == idx[k][None, :])
    m = MU0[e]
    if Q == 4:
        P = d["NSUB"]
        S = cov(t, "id")
        pe, pp = np.repeat([0, 1], P), np.tile(np.arange(1, P + 1), 2)
        D = (S[2:, 2:] [np.ix_(pe, pe)] * (pp[:, None] == pp[None, :])
             + DISPSD ** 2 * (pe[:, None] == pe[None, :]))
        if DYNAMIC:
            xp = persons(d, x)[pp - 1]
            D = D + DISPSLOPESD ** 2 * (pe[:, None] == pe[None, :]) * (xp @ xp.T)
        C = S[:2, 2:][np.ix_(e, pe)] * (idx["ID"][:, None] == pp[None, :])
        K = np.block([[K, C], [C.T, D]])
        m = np.concatenate([m, np.repeat(DISP0, P)])
    return m, K


def source_map(d, event, t):
    """Linear map from the source program's (b, slopes, z) to the same vector."""
    e, idx, x = rows_of(d, event)
    n, P = len(e), d["NSUB"]
    total = n + (2 * P if Q == 4 else 0)
    cols, names = [], []

    def add(name, block):
        names.extend((name, j) for j in range(block.shape[1]))
        cols.append(block)
    B = np.zeros((total, 2)); B[np.arange(n), e] = 1; add("b", B)
    if HASX:
        kdim = x.shape[1]                                       # slopes stored by column (kdim x events)
        slot = (lambda h, e: 2 * h + e) if DYNAMIC else (lambda h, e: h + kdim * e)      # or event by event
        B = np.zeros((total, 2 * kdim))
        for h in range(kdim):
            B[np.arange(n), slot(h, e)] = x[:, h]
        add("b_dim", B)
    if Q == 4:
        B = np.zeros((total, 2)); B[n:n + P, 0] = 1; B[n + P:, 1] = 1; add("b_disp", B)
    if DYNAMIC:
        B = np.zeros((total, 2 * kdim))
        for h in range(kdim):
            for j in (0, 1):
                B[n + j * P:n + (j + 1) * P, slot(h, j)] = persons(d, x)[:, h]
        add("b_sigma_dim", B)
    for f, k, L in (("id", "ID", d["NSUB"]), ("trl", "TRL", d["NTRL"]), ("occ", "OCC", d["NOCC"]),
                    ("tid", "TID", d["NTID"]), ("oid", "OID", d["NOID"]), ("to", "TO", d["NTO"])):
        F = np.diag(t["sd_" + f]) @ t["L_" + f]                 # effects = F * z
        q = F.shape[0]
        B = np.zeros((total, q * L))
        for j in range(q):                                      # z stored by column (q x L)
            B[np.arange(n), (idx[k] - 1) * q + j] = F[e, j]
            if f == "id" and q == 4:
                for h in (0, 1):
                    B[n + h * P + np.arange(P), np.arange(P) * q + j] = F[2 + h, j]
        add("z_" + f, B)
    return np.hstack(cols), names


def source_params(d, t, coef=None, names=None):
    """Parameter dictionary of the source program; all effects zero by default."""
    lev = dict(id=d["NSUB"], trl=d["NTRL"], occ=d["NOCC"], tid=d["NTID"], oid=d["NOID"], to=d["NTO"])
    disp = "b_sigma" if MODEL in ("g10u", "g1516") else "b_nu"
    p = {"b": MU0.copy()}
    if DYNAMIC:
        p["b_dim"], p["b_sigma_dim"] = np.zeros(d["KDIM"]), np.zeros(d["KDIM"])
    elif HASX:
        p["b_dim"] = np.zeros((d["KDIM"], 2))
    if Q == 4:
        p[disp] = DISP0.copy()
    flat = {f: np.zeros((Q if f == "id" else 2) * L) for f, L in lev.items()}
    if coef is not None:
        for (name, j), v in zip(names, coef):
            if name == "b" or DYNAMIC and name in ("b_dim", "b_sigma_dim"): p[name][j] += v
            elif name == "b_dim": p["b_dim"][j % d["KDIM"], j // d["KDIM"]] += v
            elif name == "b_disp": p[disp][j] += v
            else: flat[name[2:]][j] = v
    for f, L in lev.items():
        q = Q if f == "id" else 2
        p["z_" + f] = flat[f].reshape((q, L), order="F")
    p.update(t)
    return p


def shapes_of(d):
    """Names and shapes of the sampled coordinates of the new program."""
    P, I, O = d["NSUB"], d["NTRL"], d["NOCC"]
    slopes = d.get("KDIM", 0) // (2 if DYNAMIC else 1)
    s = [("w_pop", (2 * (O + slopes),)), ("u_po1", (P, O)), ("u_po2", (P, O))]
    if Q == 4:
        s += [("w_disp_mean", (slopes + 1, 2) if DYNAMIC else (2,)), ("w_disp", (P, 2))]
    return s + [("w_trl", (I - 1, 2)), ("w_tid", (d["NTID"], 2)), ("w_to", ((I - 1) * (O - 1), 2))]


def entries(shapes, prefix=""):
    """CSV column names of the coordinates, column-major, in the order of shapes."""
    return [prefix + ".".join([name] + [str(i + 1) for i in reversed(ix)])
            for name, s in shapes for ix in np.ndindex(tuple(reversed(s)))]


# ----------------------------------------------------------- data that must be refused
def refusals():
    """Data with a wrong layout. True where the new program stops with its message."""
    def number(key, count, how):
        def change(d, event):
            if how == "split":                          # one cell with two numbers
                d[count] += 1
                d[key][np.flatnonzero(d[key] == 1)[::2]] = d[count]
            elif how == "merged":                       # two cells with one number
                d[key][d[key] == d[count]] = 1
                d[count] -= 1
            else:                                       # a number without a score
                d[count] += 1
        return change

    def moderators(change):
        def apply(d, event):
            x = d["Xdim_vec"].reshape((-1, d["KDIM"]), order="F").copy()
            of = lambda e: np.flatnonzero((d["ID"] == 1) & (event == e if DYNAMIC else True))      # participant 1
            change(d, x, of)
            d["Xdim_vec"] = x.ravel(order="F")
        return apply

    def varying(d, x, of): x[of(0)[1], 0] += 1
    def misplaced(d, x, of): x[of(1), 0] = 0.3
    def unequal(d, x, of): x[of(1), 1] += 1

    def one_event(d, x, of):
        at = of(1)
        x[at, 0], x[at, 1] = x[at, 1], 0
        d["meas1"][at], d["meas2"][at], d["X"][at] = 1, 0, [1, 0]

    def both_events(d, event): d["X"][0] = 1
    def no_product(d, event): d["KDIM"], d["Xdim_vec"] = 4, np.tile(d["Xdim_vec"], 2)

    cells, pairs = "OID and TO must number the observed cells", "TID must number the observed person-by-trial pairs"
    cases = [("person-by-occasion cell with two numbers", number("OID", "NOID", "split"), cells),
             ("person-by-occasion cells with one number", number("OID", "NOID", "merged"), cells),
             ("trial-by-occasion cell with two numbers", number("TO", "NTO", "split"), cells),
             ("trial-by-occasion cells with one number", number("TO", "NTO", "merged"), cells),
             ("person-by-trial pair with two numbers", number("TID", "NTID", "split"), pairs),
             ("person-by-trial pairs with one number", number("TID", "NTID", "merged"), pairs),
             ("person-by-trial number without a score", number("TID", "NTID", "empty"), "Every person-by-trial level needs a score")]
    if HASX:
        cases += [("moderator that varies within a participant", moderators(varying), "The moderators must be constant within a participant")]
    if DYNAMIC:
        common = "The moderators must be common to both events"
        cases += [("moderator in the column of the other event", moderators(misplaced), common),
                  ("moderator that differs between the events", moderators(unequal), common),
                  ("participant with scores of one event", moderators(one_event), "Every participant needs scores of both events"),
                  ("score that belongs to both events", both_events, "The intercept design must be one-hot by event"),
                  ("two moderators without their product", no_product, "The person design needs one moderator, or two with their product")]
    stopped, data = {}, f"{WORK}/refused.data.json"
    for what, change, message in cases:
        d, event = design("full")
        change(d, event)
        to_json(d, data)
        r = subprocess.run([f"{BIN}/{NAME}_cc", "sample", "num_warmup=0", "num_samples=1", "adapt", "engaged=0", "random", "seed=1",
                            "init=0.1", "data", f"file={data}", "output", f"file={WORK}/refused.csv"], capture_output=True, text=True)
        stopped[what] = r.returncode != 0 and message in r.stdout + r.stderr
    return stopped


# ---------------------------------------------------------------------- the checks
def check_model():
    report = {"model": NAME, "seed": SEED, "designs": {}}
    for kind in KINDS:
        d, event = design(kind)
        data = f"{WORK}/{kind}.data.json"
        to_json(d, data)
        P, I, O = d["NSUB"], d["NTRL"], d["NOCC"]
        shapes = shapes_of(d)
        dim = sum(int(np.prod(s)) for _, s in shapes)

        # A one-draw run writes a CSV whose header fixes the column order that
        # generate_quantities expects, and gives the start scales of the SDs.
        template = f"{WORK}/{kind}.template.csv"
        call([f"{BIN}/{NAME}_cc_probe", "sample", "num_warmup=0", "num_samples=1", "adapt", "engaged=0",
              "random", "seed=1",
              "init=0.1", "data", f"file={data}", "output", f"file={template}", "sig_figs=18"])
        head, one_draw = read_csv(template)
        first = dict(zip(head, one_draw[0]))
        col = {h: j for j, h in enumerate(head)}
        scale = {f: np.array([first[f"sd_{f}.{j+1}"] / first[f"sd_{f}_unit.{j+1}"]
                              for j in range(Q if f == "id" else 2)]) for f in ("id",) + FACETS}

        def new_params(t, u):
            p, at = {}, 0
            for name, s in shapes:
                size = int(np.prod(s))
                p[name] = u[at:at + size].reshape(s, order="F"); at += size
            for f in ("id",) + FACETS:
                p[f"sd_{f}_unit"] = t["sd_" + f] / scale[f]
                p["L_" + f] = t["L_" + f]
            for k in ("rho_e", "b_nu", "b_nu_dim"):
                if k in t:
                    p[k] = t[k]
            return p

        def eta_of(points, tag):
            """Predictor (and log-dispersion totals) of the new program at given points."""
            comments = [l for l in open(template) if l.startswith("#")]
            path, out = f"{WORK}/{tag}.fit.csv", f"{WORK}/{tag}.gq.csv"
            with open(path, "w") as f:
                split = [k for k, l in enumerate(comments) if "Adaptation" in l]
                cut = split[0] if split else len(comments)
                f.writelines(l.replace("num_samples = 1\n", f"num_samples = {len(points)}\n") for l in comments[:cut])
                f.write(",".join(head) + "\n")
                f.writelines(comments[cut:cut + 3] if split else [])
                for p in points:
                    row = one_draw[0].copy()
                    for name, v in p.items():
                        v = np.asarray(v, float)
                        if v.ndim == 0: row[col[name]] = v
                        elif v.ndim == 1:
                            for j in range(v.size): row[col[f"{name}.{j+1}"]] = v[j]
                        else:
                            for a in range(v.shape[0]):
                                for b in range(v.shape[1]): row[col[f"{name}.{a+1}.{b+1}"]] = v[a, b]
                    f.write(",".join(repr(float(v)) for v in row) + "\n")
            call([f"{BIN}/{NAME}_cc_probe", "generate_quantities", f"fitted_params={path}", "data",
                  f"file={data}", "output", f"file={out}", "sig_figs=18"])
            h, v = read_csv(out)
            g = {k: j for j, k in enumerate(h)}
            if len(v) != len(points):
                raise RuntimeError(f"{tag}: {len(v)} rows for {len(points)} points")
            n = d["NOBS"]
            e1 = v[:, [g[f"probe_eta1.{j+1}"] for j in range(n)]]
            e2 = v[:, [g[f"probe_eta2.{j+1}"] for j in range(n)]]
            eta = np.hstack([e1, e2]) if PAIRED else np.where(event == 0, e1, e2)
            if Q == 4:
                eta = np.hstack([eta] + [v[:, [g[f"probe_person.{p+1}.{j}"] for p in range(P)]] for j in (3, 4)])
            if DYNAMIC:                         # the reported log likelihood: total, event 1, event 2
                said.append(v[:, [g["joint_log_lik"], g["joint_log_lik_event.1"], g["joint_log_lik_event.2"]]])
            return eta

        said = []

        def loglik_by_event(eta):
            """Gamma log density of the scores at the predictor eta, by event, from its definition."""
            n, out = d["NOBS"], [0.0, 0.0]
            for j in range(n):
                shape = math.exp(2 * (eta[j] - eta[n + event[j] * P + d["ID"][j] - 1]))      # (mean/SD)^2
                rate, y = shape / math.exp(eta[j]), d["meas"][j]
                out[event[j]] += shape * math.log(rate) - math.lgamma(shape) + (shape - 1) * math.log(y) - rate * y
            return np.array([sum(out)] + out)

        offsets, results = [], []
        for k in range(4):
            t, tag = hyper(d.get("KDIM", 1)), f"{kind}.t{k}"
            zero = np.zeros(dim)
            # Unconstrained coordinates are u / 17.3; the gradient comes back on that scale.
            lp0, g0, names = log_prob(f"{NAME}_cc_prior", new_params(t, zero), data, tag + ".u0")
            where = [names.index(c) for c in entries(shapes, "g_" if "g_w_pop.1" in names else "")]
            H = np.empty((dim, dim))
            points = [new_params(t, zero)]
            for j in range(dim):
                step = zero.copy(); step[j] = 17.3  # one unconstrained unit
                points.append(new_params(t, step))
                _, g, _ = log_prob(f"{NAME}_cc_prior", points[-1], data, tag + ".u")
                H[:, j] = g0[where] - g[where]      # precision matrix of the coordinates
            asym = np.abs(H - H.T).max() / np.abs(H).max()
            H = (H + H.T) / 2
            # A program that lost a prior term has no proper density in its coordinates. Say so instead
            # of stopping in a factorization below.
            try:
                np.linalg.cholesky(H)
            except np.linalg.LinAlgError:
                low = np.linalg.eigvalsh(H)
                print(NAME, "FAIL", json.dumps(dict(reason="the coordinates have no proper Gaussian density", point=tag,
                                                    smallest_eigenvalue=float(low[0]), largest_eigenvalue=float(low[-1]))))
                sys.exit(1)
            eta = eta_of(points, tag)
            J = (eta[1:] - eta[0]).T
            m, K = dense(d, event, t)
            centre = np.linalg.solve(H, g0[where])
            mean_new = eta[0] + J @ centre
            cov_new = J @ np.linalg.solve(H, J.T)
            mean_err = np.abs(mean_new - m).max()
            cov_err = np.abs(cov_new - K).max() / np.abs(np.diag(K)).max()
            # A relative error that also sees small directions: generalized eigenvalues.
            w, V = np.linalg.eigh(K)
            use = w > 1e-10 * w.max()
            S = (V[:, use] / np.sqrt(w[use])).T
            ratio = np.linalg.eigvalsh(S @ cov_new @ S.T)
            rank_new = np.linalg.matrix_rank(cov_new, tol=1e-9 * w.max(), hermitian=True)

            logdet = np.linalg.slogdet(H)
            marginal_new = lp0 + 0.5 * g0[where] @ centre - 0.5 * logdet[1] + 0.5 * dim * np.log(2 * np.pi)
            lp_src, _, _ = log_prob(f"{MODEL}_src_prior", source_params(d, t), data, tag + ".s0")
            offsets.append(marginal_new - lp_src)

            # Likelihood at a shared predictor.
            u = centre * 17.3 + 17.3 * np.linalg.solve(np.linalg.cholesky(H).T, rng.normal(size=dim))
            pu = new_params(t, u)
            eta_u = eta_of([pu], tag + ".r")[0]
            reported = np.abs(said[-1][0] - loglik_by_event(eta_u)).max() if DYNAMIC else 0.0
            # The premise. The predictor and the log prior were measured at zero and at single steps, where a
            # product of two coordinates vanishes. At this point it does not.
            x = u / 17.3
            prior_u = log_prob(f"{NAME}_cc_prior", pu, data, tag + ".b")[0]
            premise = max(np.abs(eta_u - eta[0] - J @ x).max(), abs(prior_u - lp0 - g0[where] @ x + 0.5 * x @ H @ x))
            A, cn = source_map(d, event, t)
            coef, *_ = np.linalg.lstsq(A, eta_u - m, rcond=None)
            fit = np.abs(A @ coef + m - eta_u).max()
            ps = source_params(d, t, coef, cn)
            lik_new = log_prob(f"{NAME}_cc", pu, data, tag + ".a")[0] - prior_u
            lik_src = (log_prob(f"{MODEL}_src", ps, data, tag + ".c")[0]
                       - log_prob(f"{MODEL}_src_prior", ps, data, tag + ".d")[0])
            results.append(dict(mean_error=mean_err, covariance_relative_error=cov_err,
                                generalized_eigenvalue_min=float(ratio.min()),
                                generalized_eigenvalue_max=float(ratio.max()),
                                rank_model=int(use.sum()), rank_new=int(rank_new), hessian_asymmetry=asym,
                                predictor_match=fit, loglik_new=lik_new, loglik_source=lik_src,
                                reported_loglik_error=float(reported), premise_error=float(premise),
                                loglik_difference=lik_new - lik_src))
        offsets = np.array(offsets)
        report["designs"][kind] = dict(
            dimension_new=dim, rows=int(d["NOBS"]), points=results,
            marginal_offsets=offsets.tolist(), marginal_offset_spread=float(np.ptp(offsets)))

    worst = lambda key: max(abs(p[key]) for g in report["designs"].values() for p in g["points"])
    report["worst"] = dict(
        mean_error=worst("mean_error"), covariance_relative_error=worst("covariance_relative_error"),
        eigenvalue_departure=max(max(abs(p["generalized_eigenvalue_min"] - 1), abs(p["generalized_eigenvalue_max"] - 1))
                                 for g in report["designs"].values() for p in g["points"]),
        rank_mismatch=max(abs(p["rank_model"] - p["rank_new"]) for g in report["designs"].values() for p in g["points"]),
        marginal_offset_spread=max(g["marginal_offset_spread"] for g in report["designs"].values()),
        predictor_match=worst("predictor_match"), loglik_difference=worst("loglik_difference"),
        reported_loglik_error=worst("reported_loglik_error"), premise_error=worst("premise_error"))
    w = report["worst"]
    report["pass"] = bool(w["mean_error"] < 1e-7 and w["covariance_relative_error"] < 1e-7
                          and w["eigenvalue_departure"] < 1e-5 and w["rank_mismatch"] == 0
                          and w["marginal_offset_spread"] < 1e-6 and w["predictor_match"] < 1e-8
                          and w["loglik_difference"] < 1e-6 and w["reported_loglik_error"] < 1e-6
                          and w["premise_error"] < 1e-6)
    report["refused"] = refusals()
    accepted = [what for what, stopped in report["refused"].items() if not stopped]
    report["pass"] = report["pass"] and not accepted
    json.dump(report, open(OUT, "w"), indent=1)
    print(NAME, "PASS" if report["pass"] else "FAIL", json.dumps(w), *(f"accepted: {what};" for what in accepted))
    sys.exit(0 if report["pass"] else 1)


if __name__ == "__main__":
    check_model()
