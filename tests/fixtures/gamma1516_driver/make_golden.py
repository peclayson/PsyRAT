"""Golden fit file of the validation driver of Gamma analyses 15 and 16.

    python3 make_golden.py <folder of the scoring tools (harness/scoring)>

Writes golden.fit.json and golden.draws.bin next to this script, with the REFERENCE
writer of the scoring tools (fitfile.write), from draws that MATLAB reproduces bit for
bit: the Lehmer streams of tests/helpers/PsyRATGammaGateFixture.baseNormal (seed
20261120, 8,000 draws, 9 streams), each mapped by one multiplication and one addition.
tests/TestGamma1516Driver.m builds the same arrays, writes them with
PsyRATGamma1516Driver.writeFitFile, and requires the same bytes in the binary and the
same content in the metadata. A test on the scoring side can read the two files as an
example of what the MATLAB driver writes (schema psyrat-g1516-fit/1).

The file is an EXAMPLE OF THE FORMAT. Its quantities are not results of any fit, and its
gate record says "passed" because the R cross-check (gate_check.R) agrees that these
independent draws pass every criterion; make_golden.py does not compute a gate.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED, ITER, CHAINS, STREAMS = 20261120, 2000, 4, 9


def base_normal(seed, ndraws, nstreams):
    """PsyRATGammaGateFixture.baseNormal: state <- mod(48271 * state, 2^31 - 1); a value is
    the sum of twelve consecutive uniforms minus six, accumulated from zero; filled row by
    row. Every product is below 2^47 and so exact in a double."""
    modulus, multiplier = 2147483647.0, 48271.0
    state = float(seed)
    z = np.zeros((ndraws, nstreams))
    for t in range(ndraws):
        for j in range(nstreams):
            acc = 0.0
            for _ in range(12):
                state = float(np.fmod(multiplier * state, modulus))
                acc = acc + state / modulus
            z[t, j] = acc - 6.0
    return z


def main(scoring):
    sys.path.insert(0, scoring)
    import config
    import fitfile
    from kernels import quantile_type5
    loaded = config.load(None)
    configured = (loaded[0] if isinstance(loaded, tuple) else loaded)["runs"]["missing_occasions"]
    z = base_normal(SEED, ITER * CHAINS, STREAMS)
    col = lambda j: z[:, j].reshape((ITER, CHAINS), order="F")     # rows are chain-major
    draws = [0.6 + 0.05 * col(0),          # surface.CES.reference.G   bounded
             0.15 + 0.012 * col(1),        # varcomp.s_o,1             positive
             0.2 + 0.04 * col(2),          # varcomp.rho_o             signed
             -1000.0 + 5.0 * col(3),       # loglik.joint              signed
             0.9 + 0.05 * col(4)]          # surface.reference.sige    positive, not gated
    sampler = {"lp__": -5000.0 + 3.0 * col(5), "energy__": 5000.0 + 3.0 * col(6),
               "divergent__": np.zeros((ITER, CHAINS)), "treedepth__": 5.0 * np.ones((ITER, CHAINS))}
    na = "not_applicable"
    crit = lambda **k: dict({c: na for c in fitfile.CRITERIA}, **k)
    p3 = dict(c_rhat="passed", c_ess_bulk="passed", c_ess_tail="passed")

    def q(name, cls, x, gated, interval, criteria):
        lo = hi = None
        if interval:
            lo, hi = quantile_type5(x, 0.025), quantile_type5(x, 0.975)
        return {"name": name, "class": cls, "in15": gated, "in16": gated, "primary15": False, "primary16": False,
                "generating_value": None, "has_printed_interval": bool(interval), "printed_lower": lo,
                "printed_upper": hi, "structural_constant": None,
                # not_certified: the gate's column of that name (gate record schema 2), '' for a
                # quantity whose tail-k rule is met or does not apply.
                "matlab": {"outcome": "passed" if gated else "not_gated", "not_certified": "", "criteria": criteria,
                           # The numbers the gate computed. This example carries the mean and the
                           # SD (divisor N - 1) and null for the diagnostics, which only the
                           # production kernel computes.
                           "values": {"rhat": None, "ess_bulk": None, "ess_tail": None, "ess_mean": None,
                                      "mcse_mean": None, "ess_lower": None, "ess_upper": None, "khat": None,
                                      "mean": float(np.mean(x)), "sd": float(np.std(x, ddof=1))}}}

    quantities = [
        q("surface.CES.reference.G", "bounded", draws[0], True, False, crit(c_mcse_abs="passed", **p3)),
        q("varcomp.s_o,1", "positive", draws[1], True, True,
          crit(c_mcse_rel_mean="passed", c_mcse_rel_sd="passed", c_ess_lower="passed", c_ess_upper="passed",
               c_khat="passed", **p3)),
        q("varcomp.rho_o", "signed", draws[2], True, True,
          crit(c_mcse_rel_sd="passed", c_ess_lower="passed", c_ess_upper="passed", **p3)),
        q("loglik.joint", "signed", draws[3], True, False, crit(c_mcse_rel_sd="passed", **p3)),
        q("surface.reference.sige", "positive", draws[4], False, False, crit()),
    ]
    # The sampler part with the frozen-stretch criterion (owner ruling 2 of 2026-11-20): the
    # longest run of identical lp__ values of each chain (1: no value repeats in these draws)
    # and the shortest run that fails. The marks and the descriptive what-if record of each
    # analysis are empty: no quantity of this example has an unmet tail-k rule.
    samp = {"c_divergent": "passed", "c_treedepth": "passed", "c_ebfmi": "passed", "c_frozen": "passed",
            "lp_longest_repeat_run": [1, 1, 1, 1], "lp_frozen_run_min": 10}
    marks = {"count": 0, "n_khat_high": 0, "n_khat_unavailable": 0, "quantities": [], "count_at_kind": [0, 0, 0],
             "n_participant_rows": 0}
    whatif = {"question": "format example", "count": 0, "quantities": [], "khat": [], "reasons": [],
              "would_pass": True, "verdict_would_differ": False}
    gate = {a: {"passed": True, "codes": [], "refit_allowed": False, "sampler": samp,
                "mean_not_certified": marks, "whatif_not_a_criterion": whatif} for a in ("15", "16")}
    meta = {"schema": fitfile.SCHEMA, "fit_id": "golden", "dataset_id": "golden-dataset",
            "data_sha256": "245209f58f6fe3457a53deb88d41673293cfd209b34ebbc59fe8ac471fa0fe42",
            # Required since revision 5 of the scoring tools: the hash of the generated table
            # (equal to data_sha256), and the record of the generating values. This example
            # carries none, says why, and so has no primary flag.
            "data_sha256_generated": "245209f58f6fe3457a53deb88d41673293cfd209b34ebbc59fe8ac471fa0fe42",
            "generating_values": {"written": False, "withheld_reason": "format_example_without_generating_values",
                                  "required_for_ranks": True, "remainder_reading": None},
            # Required since revision 7 of the scoring tools: how the designs with missing
            # occasions were generated, as the driver writes it at the top level of every fit
            # file (run_spec.missing_occasions), with the configured value beside it.
            # The value the scoring configuration fixes (runs.missing_occasions), read from it
            # here, so that regenerating after the configuration changes gives a file the
            # validator accepts. The golden design has no missing occasion under either value.
            "missing_occasions": configured, "missing_occasions_configured": configured,
            # The product's decision after the fit, as the driver copies it into every fit file.
            "decision": "accept", "decision_reason": "gate_passed", "early_check_passed": True,
            "early_check_unavailable": False,
            "role": "S1", "design": "one_moderator", "cell": None, "stratum": 1, "run_index": 1,
            "seed": 20261120, "fit_index": 1, "is_first_fit": True, "is_refit": False,
            "sampler": {"chains": CHAINS, "warmup": 1000, "sampling": ITER, "max_treedepth": 12},
            "draws": {"sampler_columns": list(fitfile.SAMPLER_COLUMNS)},
            "quantities": quantities, "gate": gate, "elapsed_minutes": 1.5,
            "provenance": {"commit": "golden", "matlab_version": "none", "cmdstan_version": "none",
                           "policy_version": 4}}
    path = fitfile.write(HERE, meta, draws, sampler)
    print(path)


if __name__ == "__main__":
    main(sys.argv[1])
