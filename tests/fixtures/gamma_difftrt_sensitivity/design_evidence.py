"""Design evidence for tests/TestGammaDifftrtSensitivity.m (unit 8b). NOT MATLAB.

The figures marked "port" in that test class come from this script. It drives the Python port of the occasion-prior
marginal engine (../gamma_difftrt_occ_marginal/prototype_quadrature.py) on the inputs the tests use and prints the
row screens the MATLAB record should find. Nothing printed here is asserted as a number by a test; the tests assert
what MATLAB computes, and these figures say why each scenario was chosen and how much room it has.

Run from any folder:   python3 design_evidence.py > design_evidence.txt     (about two minutes)

What the port covers and what it does not.
  - The weights (log m_q - log m_p), the quadrature flags and the Kish effective sample size are the port's
    transcription of psyrat_gamma_difftrt_occ_marginal.
  - The weight k is a transcription of psyrat_pareto_khat (Zhang and Stephens profile fit, prior weight 10 at 0.5)
    with the tail length ceil(3*sqrt(N/r_eff)). MATLAB takes r_eff from the chain-aware tail effective sample size
    of the weights, which this script does not compute; section 3 scans r_eff from 0.5 to 2.
  - The cells of the table (the calculators, the influence values of real quantities) have no port. Section 5 uses
    stand-in cell values to show the k of the influence values under the planted weights.

Scenarios (see the header of the test class).
  D   the default gate fixture: occasion effects 0.01 * Z(:,50:53) of the Lehmer stream with seed 20261101.
  K   synthetic_nocc2.bin, fitted half-normal(0.15);  K2  calibration_nocc2_halft3_050.bin, fitted half-t(3, 0.50).
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE = os.path.join(os.path.dirname(HERE), 'gamma_difftrt_occ_marginal')
sys.path.insert(0, ENGINE)
import prototype_quadrature as pq  # noqa: E402

# The six alternatives of psyrat_gamma_difftrt_policy, in its order (engine names).
ALT = [('halft3', 0.5), ('halft3', 0.35), ('halft3', 0.10), ('halfnormal', 0.25), ('halfnormal', 0.10),
       ('halfnormal', 0.05)]


def priors(fitted):
    """Fitted prior first, then the six alternatives; tail scale 1 and LKJ shape 1 (the defaults)."""
    return [dict(family=f, scale=s, tail_scale=1.0, lkj=1.0) for f, s in [fitted] + ALT]


def readbin(name, rows, cols):
    """A float32, column-major fixture of the engine's test."""
    return np.fromfile(os.path.join(ENGINE, name), dtype='<f4').astype(float).reshape((rows, cols), order='F')


def lehmer(seed, ndraws, nstreams):
    """PsyRATGammaGateFixture.baseNormal: sums of twelve Lehmer uniforms minus six, filled row by row."""
    mod, mult, state = 2147483647, 48271, seed
    z = np.zeros((ndraws, nstreams))
    for t in range(ndraws):
        for j in range(nstreams):
            acc = 0.0
            for _ in range(12):
                state = (mult * state) % mod
                acc += state / mod
            z[t, j] = acc - 6
    return z


def s_of(o):
    """S = O'O of occasion effects given as columns O11, O21, O12, O22, with 1 - r^2 = det(O)^2/(S11*S22)."""
    s11 = o[:, 0] ** 2 + o[:, 1] ** 2
    s22 = o[:, 2] ** 2 + o[:, 3] ** 2
    s12 = o[:, 0] * o[:, 2] + o[:, 1] * o[:, 3]
    det = o[:, 0] * o[:, 3] - o[:, 1] * o[:, 2]
    return np.stack([s11, s22, s12, det ** 2 / (s11 * s22)], axis=1)


def gpd_k(y):
    """psyrat_pareto_khat, local_gpd_profile_fit and the prior of local_fit_upper_tail, on exceedances y."""
    y = np.sort(y)
    n = len(y)
    m = 30 + int(math.floor(math.sqrt(n)))
    j = np.arange(1, m + 1)
    theta = 1 / y[-1] + (1 - np.sqrt(m / (j - 0.5))) / (3 * y[int(math.floor(n / 4 + 0.5)) - 1])
    shape = np.array([np.mean(np.log1p(-t * y)) for t in theta])
    profile = n * (np.log(-theta / shape) - shape - 1)
    w = np.exp(profile - profile.max())
    w /= w.sum()
    k_raw = np.mean(np.log1p(-np.sum(theta * w) * y))
    return (n * k_raw + 10 * 0.5) / (n + 10)


def khat(x, r_eff=1.0):
    """Right-tail k of x with the tail length psyrat_pareto_khat takes at relative efficiency r_eff."""
    x = np.sort(x)
    m = int(math.ceil(3 * math.sqrt(len(x) / r_eff)))
    tail = x[-m:] - x[-m - 1]
    if tail.max() == tail.min():
        return float('nan')
    return gpd_k(tail)


def run(s, fitted, opts=None):
    with np.errstate(all='ignore'):
        return pq.occ_marginal(s, 2, priors(fitted), None, opts or {})


def rows(logw, label):
    print(label)
    for j, (fam, scale) in enumerate(ALT):
        lw = logw[:, j]
        w = np.exp(lw - np.nanmax(lw))
        kish = np.nansum(w) ** 2 / np.nansum(w ** 2) / len(w)
        const = np.nanmax(lw) == np.nanmin(lw)
        k = float('nan') if const else khat(w[np.isfinite(w)])
        print('   %d %-10s %.2f  Kish %6.2f%%  weight k %6.2f  log weight from %7.2f to %5.2f%s'
              % (j + 1, fam, scale, 100 * kish, k, np.nanmin(lw), np.nanmax(lw), '  CONSTANT' if const else ''))


def main():
    z = lehmer(20261101, 4000, 64)
    r = 0.01 * z[:, 49:53]
    s_d = s_of(r)

    print('1. Row screens')
    r0 = run(s_d, ('halfnormal', 0.15))
    print('   D: draws by engine reason code', np.bincount(r0['quad']['reason']), ' flagged per alternative',
          (~r0['quad']['ok_weight']).sum(0))
    rows(r0['logw'], '   D, fitted half-normal(0.15)')
    rc = run(s_d, ('halft3', 0.35))
    rows(rc['logw'], '   D, fitted half-t(3, 0.35)')
    shift = rc['logw'] - (r0['logw'] - r0['logw'][:, [1]])
    print('   custom-prior identity: max |custom - (default - default column 2)| = %.3g; default column 2 from %.3f to %.3f'
          % (np.abs(shift).max(), r0['logw'][:, 1].min(), r0['logw'][:, 1].max()))
    x_k = readbin('synthetic_nocc2.bin', 8000, 7)
    r_k = run(s_of(x_k[:, 3:]), ('halfnormal', 0.15))
    rows(r_k['logw'], '   K, fitted half-normal(0.15)')
    x_k2 = readbin('calibration_nocc2_halft3_050.bin', 8000, 7)
    r_k2 = run(s_of(x_k2[:, 3:]), ('halft3', 0.50))
    rows(r_k2['logw'], '   K2, fitted half-t(3, 0.50)')

    print('2. Quadrature paths on D')
    q = run(s_d, ('halfnormal', 0.15), dict(tol_shell=1e-30))
    print('   shell tolerance 1e-30: flagged per alternative', (~q['quad']['ok_weight']).sum(0),
          ' shell mass from %.2g to %.2g' % (q['quad']['shell'].min(), q['quad']['shell'].max()))
    q = run(s_d, ('halfnormal', 0.15), dict(L_u=0.5))
    print('   L_u 0.5: flagged per alternative', (~q['quad']['ok_weight']).sum(0),
          ' smallest shell mass %.4f' % q['quad']['shell'].min())
    rows(q['logw'], '   D with L_u 0.5 (the Kish and weight-k screens must still pass)')
    r2 = r.copy()
    r2[16, 1] = 2 * r2[16, 0]
    r2[16, 3] = 2 * r2[16, 2]
    q = run(s_of(r2), ('halfnormal', 0.15))
    print('   draw 17 collinear: reason codes', np.bincount(q['quad']['reason']), ' code of draw 17:',
          q['quad']['reason'][16])

    print('3. Weight k of K against the tail length (r_eff 0.5, 0.7, 0.85, 1, 1.2, 1.5, 2)')
    for j, (fam, scale) in enumerate(ALT):
        w = np.exp(r_k['logw'][:, j] - r_k['logw'][:, j].max())
        print('   %d %-10s %.2f ' % (j + 1, fam, scale),
              ' '.join('%5.2f' % khat(w, e) for e in (0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0)))

    print('4. Planted weights on D: log weight plus factor * E, E = -log(column 2 of uniforms.bin, rows 1 to 4000)')
    u = readbin('uniforms.bin', 20000, 3)[:4000, 1]
    print('   uniforms from %.3g to %.6f' % (u.min(), u.max()))
    e = -np.log(u)
    for factor, col in [(1.2, 2), (1.2, 1)]:
        lw = r0['logw'][:, col] + factor * e
        w = np.exp(lw - lw.max())
        print('   factor %.1f on alternative %d: Kish %.3f%%, weight k %.2f, largest normalized weight %.3f'
              % (factor, col + 1, 100 * w.sum() ** 2 / (w ** 2).sum() / len(w), khat(w), (w / w.sum()).max()))

    print('5. k of the absolute influence values under exp(1.2 E), stand-in cell values (r_eff 0.5, 1, 2)')
    w = np.exp(1.2 * e - (1.2 * e).max())
    wn = w / w.sum()
    g = np.random.default_rng(7)
    stand_ins = [('normal', g.standard_normal(4000)), ('lognormal', np.exp(g.standard_normal(4000))),
                 ('inverse-square tail', 0.01 / g.random(4000)), ('beta(8, 2)', g.beta(8, 2, 4000))]
    for name, h in stand_ins:
        infl = np.abs(w * (h - np.sum(wn * h)) / w.mean())
        order = np.argsort(h)
        pos = np.cumsum(wn[order]) - wn[order] / 2
        frac = [np.sum(wn * (h <= np.interp(p, pos, h[order]))) for p in (0.025, 0.975)]
        print('   %-20s %s   weighted fraction at the endpoints %.4f %.4f'
              % (name, ' '.join('%5.2f' % khat(infl, e_) for e_ in (0.5, 1.0, 2.0)), frac[0], frac[1]))

    print('6. The shortcut (stored theta under the new weights) against the prior means of s^2')
    def prior_s(family, scale, n=2_000_000):
        gg = np.random.default_rng(1)
        zz = gg.standard_normal(n)
        if family == 'halft3':
            zz = zz / np.sqrt(gg.chisquare(3, n) / 3)
        s = np.abs(zz) * scale
        return s[gg.random(n) < np.exp(-s ** 4)]
    for label, x, res, picks in [('K', x_k, r_k, [4, 5]), ('K2', x_k2, r_k2, [1, 3])]:
        f = {'s1^2': x[:, 0] ** 2, 's2^2': x[:, 1] ** 2,
             's1^2 + s2^2 - 2 rho s1 s2': x[:, 0] ** 2 + x[:, 1] ** 2 - 2 * x[:, 2] * x[:, 0] * x[:, 1]}
        for j in picks:
            w = np.exp(res['logw'][:, j] - res['logw'][:, j].max())
            wn = w / w.sum()
            s2 = np.mean(prior_s(*ALT[j]) ** 2)
            for name, v in f.items():
                truth = s2 if name[2] == '^' and len(name) == 4 else 2 * s2
                m = np.sum(wn * v)
                se = math.sqrt(np.sum(wn ** 2 * (v - m) ** 2))
                print('   %-2s row %d %-26s shortcut %.5f  truth %.5f  ratio %.2f  z %.1f'
                      % (label, j + 1, name, m, truth, m / truth, (m - truth) / se))

    print('7. Stored occasion SDs and correlation against their redraw under the fitted prior (z_paired)')
    print('   columns per parameter: mean, fraction at or below the pooled 2.5% point, the same at 97.5%')
    def paired(x, y):
        out = []
        d = x - y
        out.append(d.mean() / (d.std(ddof=1) / math.sqrt(len(d))))
        for p in (0.025, 0.975):
            q = np.quantile(np.concatenate([x, y]), p)
            d = (x <= q).astype(float) - (y <= q).astype(float)
            out.append(d.mean() / (d.std(ddof=1) / math.sqrt(len(d))))
        return out
    for label, x, fitted in [('K', x_k, ('halfnormal', 0.15)), ('K2', x_k2, ('halft3', 0.50))]:
        one = [dict(family=fitted[0], scale=fitted[1], tail_scale=1.0, lkj=1.0)]
        for seed in (3, 4):
            uu = np.random.default_rng(seed).random((8000, 3))
            with np.errstate(all='ignore'):
                th = pq.occ_marginal(s_of(x[:, 3:]), 2, one, uu, {})['theta'][:, :, 0]
            for what, scale in [('as stored (premise holds)', 1.0), ('stored SDs times 1.10', 1.10),
                                ('stored SDs times 1.25', 1.25)]:
                z = [paired(x[:, k] * (scale if k < 2 else 1.0), th[:, k]) for k in range(3)]
                print('   %-2s uniforms %d %-26s s1 %s | s2 %s | rho %s'
                      % (label, seed, what, *[' '.join('%6.1f' % v for v in r) for r in z]))
    print('   (the rows of these sets are independent, so the standard error of the mean difference is its SD over')
    print('   root N; the MATLAB record uses the chain-aware kernel on the same difference series)')


if __name__ == '__main__':
    main()
