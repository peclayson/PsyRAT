#!/usr/bin/env python3
"""Random inputs for tests/TestGammaDifftrtOccMarginal.m.

Writes seven binary files (IEEE 754 float32, little endian, column major, so
that MATLAB reads them with fread(fid, [rows cols], 'single=>double')) and
draw_fixtures.json, which records their dimensions, seeds and SHA-256.

  uniforms.bin         20000 x 3 uniform numbers strictly inside (0,1), each
                       an odd multiple of 2^-24 (exact in float32). The redraw
                       tests and the importance-weighting tests pass these to
                       the function; the function itself never draws random
                       numbers.
  synthetic_nocc2.bin  8000 x 7: draws of (theta, O) from the joint
                       distribution p(theta) N(O | 0, Sigma(theta)) with NO
                       likelihood, for two occasions under the shipped fitted
                       prior (half-normal(0, 0.15) cores, tail scale 1, LKJ 1).
                       Columns: s1, s2, rho, then O column-major
                       (O11, O21, O12, O22; O_ok is occasion o, event k).
  synthetic_nocc3.bin  8000 x 9: the same for three occasions under a stored
                       custom fitted prior (half-t(3) cores of scale 0.35).
                       Columns: s1, s2, rho, O11, O21, O31, O12, O22, O32.

  calibration_nocc<n>_<family>_<scale>.bin
                       Four more sets of 8000 draws in the same layout, each
                       under the prior its name states (tail scale 1, LKJ 1),
                       for the calibration test of the redraw.

Because there is no likelihood, the "posterior" of these draws is the prior,
and the expectation of any function of theta under an alternative prior is a
one-dimensional integral (crosscheck_reference.R, "prior_moments"). That is the
known answer the importance-weighting test compares with.

The values are rounded to float32 BEFORE anything is derived from them: the
test forms S = O'O in double precision from the stored O, so S is positive
semidefinite to rounding for every draw.

Sampling: an SD is drawn from its core (|normal| or |Student-t(3)| times the
scale) and accepted with probability exp(-(s/tail)^4), which is exact rejection
sampling for the product density. rho is 2*Beta(lkj, lkj) - 1, the LKJ(lkj)
marginal of a 2 x 2 correlation. O = Z * chol(Sigma)' with Z standard normal.

Requires Python 3 and numpy. Seeds are fixed below. The files were written
with numpy 2.5.0; another numpy version is not guaranteed to reproduce the
same stream, so the SHA-256 values in draw_fixtures.json identify the files
the tests were written against.
"""
import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def sample_sd(rng, n, family, scale, tail):
    out = np.empty(0)
    while out.size < n:
        m = 2 * (n - out.size) + 64
        if family == "halfnormal":
            s = np.abs(rng.standard_normal(m)) * scale
        elif family == "halft3":
            s = np.abs(rng.standard_t(3, m)) * scale
        else:
            raise ValueError(family)
        keep = rng.random(m) < np.exp(-(s / tail) ** 4)
        out = np.concatenate([out, s[keep]])
    return out[:n]


def synthetic(seed, n_draws, nocc, family, scale, tail, lkj):
    rng = np.random.default_rng(seed)
    s1 = sample_sd(rng, n_draws, family, scale, tail)
    s2 = sample_sd(rng, n_draws, family, scale, tail)
    rho = 2.0 * rng.beta(lkj, lkj, n_draws) - 1.0
    z = rng.standard_normal((n_draws, nocc, 2))
    o1 = s1[:, None] * z[:, :, 0]
    o2 = s2[:, None] * (rho[:, None] * z[:, :, 0] + np.sqrt(1.0 - rho[:, None] ** 2) * z[:, :, 1])
    return np.column_stack([s1, s2, rho, o1, o2])


def write_bin(name, array):
    a32 = np.asarray(array, dtype="<f4")
    data = a32.flatten(order="F").tobytes()
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(data)
    return {"file": name, "rows": int(a32.shape[0]), "cols": int(a32.shape[1]),
            "precision": "float32 little endian, column major",
            "sha256": hashlib.sha256(data).hexdigest()}


def main():
    record = {"software": {"numpy": np.__version__}, "files": {}}

    rng = np.random.default_rng(2026111901)
    u = (np.floor(rng.random((20000, 3)) * 2 ** 23) + 0.5) / 2 ** 23
    assert u.min() > 0 and u.max() < 1 and np.array_equal(u, u.astype("<f4").astype(float))
    record["files"]["uniforms"] = dict(write_bin("uniforms.bin", u), seed=2026111901)

    a = synthetic(2026111902, 8000, 2, "halfnormal", 0.15, 1.0, 1.0)
    record["files"]["synthetic_nocc2"] = dict(
        write_bin("synthetic_nocc2.bin", a), seed=2026111902, nocc=2,
        fitted={"family": "halfnormal", "scale": 0.15, "tail_scale": 1.0, "lkj": 1.0},
        columns=["s1", "s2", "rho", "O11", "O21", "O12", "O22"])

    b = synthetic(2026111903, 8000, 3, "halft3", 0.35, 1.0, 1.0)
    record["files"]["synthetic_nocc3"] = dict(
        write_bin("synthetic_nocc3.bin", b), seed=2026111903, nocc=3,
        fitted={"family": "halft3", "scale": 0.35, "tail_scale": 1.0, "lkj": 1.0},
        columns=["s1", "s2", "rho", "O11", "O21", "O31", "O12", "O22", "O32"])

    # Four more sets of the same kind for the calibration test of the redraw
    # (added after the first three; their seeds leave the first three unchanged).
    extra = [("calibration_nocc2_halft3_050", 2026111904, 2, "halft3", 0.50),
             ("calibration_nocc2_halfnormal_005", 2026111905, 2, "halfnormal", 0.05),
             ("calibration_nocc3_halfnormal_015", 2026111906, 3, "halfnormal", 0.15),
             ("calibration_nocc3_halfnormal_005", 2026111907, 3, "halfnormal", 0.05)]
    for name, seed, nocc, family, scale in extra:
        x = synthetic(seed, 8000, nocc, family, scale, 1.0, 1.0)
        cols = ["s1", "s2", "rho"] + ["O%d1" % (o + 1) for o in range(nocc)] \
            + ["O%d2" % (o + 1) for o in range(nocc)]
        record["files"][name] = dict(
            write_bin(name + ".bin", x), seed=seed, nocc=nocc,
            fitted={"family": family, "scale": scale, "tail_scale": 1.0, "lkj": 1.0}, columns=cols)

    with open(os.path.join(HERE, "draw_fixtures.json"), "w") as f:
        json.dump(record, f, indent=1)
        f.write("\n")
    for k, v in record["files"].items():
        print(k, v["rows"], "x", v["cols"], v["sha256"][:16])


if __name__ == "__main__":
    main()
