#!/usr/bin/env python3
"""Assemble reference.json, the one file of reference values that
tests/TestGammaDifftrtOccMarginal.m reads, from the two independent
computations:

  reference_method_a.json   generate_reference.py   (Gauss-Legendre product rule)
  reference_method_b.json   crosscheck_reference.R  (adaptive, Bessel closed form)

Rule for the value stored per case: method A where it exists (it also supplies
the conditional distribution of the "detail" cases), otherwise method B (the
nearly singular cases). Where both exist, their largest absolute difference in
log m is stored next to the value, and this script stops if it exceeds 1e-10.
The moments of the priors come from method B and are recomputed here by
Gauss-Legendre quadrature as a check (stop above 1e-11 relative).

The conditional-distribution values of conditional_reference.R (one file per
task under conditional_parts/) are merged as well: the "detail" record of the
nearly singular case, in the layout method A uses for its own detail cases,
and the exact quantiles of the redraw at fixed uniforms ("quantile_map").

No value is taken from the MATLAB code or from prototype_quadrature.py.

Usage (after the three generators):  python3 assemble_reference.py
"""
import glob
import json
import math
import os

import numpy as np

import generate_reference as gen

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, name)) as f:
        return json.load(f)


def main():
    spec = load("reference_cases.json")
    inputs = load("reference_inputs.json")
    A = load("reference_method_a.json")
    B = load("reference_method_b.json")

    prior_sets = {}
    for name, ps in spec["prior_sets"].items():
        prior_sets[name] = {"tail_scale": ps["tail_scale"], "lkj": ps["lkj"],
                            "family": [c["family"] for c in ps["cores"]],
                            "scale": [c["scale"] for c in ps["cores"]]}

    cases = []
    details = {}
    worst = 0.0
    for case in spec["cases"]:
        cid = case["id"]
        a = A["cases"].get(cid)
        b = B["cases"].get(cid)
        la = [p["logm"] for p in a["priors"]] if a else None
        lb = list(b["logm"]) if b else None
        if la is not None and lb is not None:
            diff = max(abs(x - y) for x, y in zip(la, lb))
            worst = max(worst, diff)
            source = "A, confirmed by B"
        else:
            diff = -1.0                           # -1: only one method applies
            source = "A only (no closed form for this LKJ shape)" if la is not None else \
                "B only (nearly singular S)"
        cases.append({"id": cid, "nocc": case["nocc"], "prior_set": case["prior_set"],
                      "S11": inputs[cid]["S11"], "S22": inputs[cid]["S22"],
                      "S12": inputs[cid]["S12"], "one_minus_r2": inputs[cid]["one_minus_r2"],
                      "logm": la if la is not None else lb,
                      "source": source, "max_abs_diff_between_methods": diff})
        if a and "s1_points" in a["priors"][0]:
            details[cid] = {"priors": [
                {k: p[k] for k in ("s1_points", "s1_cdf", "s2_points", "s2_cdf", "rho_points",
                                   "rho_cdf", "mean_s1_s2_rho", "cross_a", "cross_b", "cross_c",
                                   "p_s1_le_a_and_s2_le_b", "p_s2_le_b_and_rho_le_c")}
                for p in a["priors"]]}
    if worst > 1e-10:
        raise SystemExit("methods A and B disagree by %.3e" % worst)

    # Prior moments (method B), checked by an independent quadrature.
    moments = {}
    worst_m = 0.0
    for name, pm in B["prior_moments"].items():
        tail = pm["tail_scale"]
        rows = {"tail_scale": tail, "lkj": pm["lkj"], "mean_rho2": pm["mean_rho2"],
                "family": [], "scale": [], "mean_s": [], "mean_s2": [],
                "mean_s2_over_1_plus_s2": []}
        for core in pm["cores"]:
            hi = 4.0 * tail
            if core["family"] == "halfnormal":
                hi = min(hi, 40.0 * core["scale"])
            s, w, _ = gen.gauss_legendre(0.0, hi, hi / 400.0, 12)
            f = w * np.exp(gen.log_core(s, core["family"], core["scale"]) - (s / tail) ** 4)
            z = float(f.sum())
            chk = {"mean_s": float((f * s).sum()) / z, "mean_s2": float((f * s * s).sum()) / z,
                   "mean_s2_over_1_plus_s2": float((f * s * s / (1 + s * s)).sum()) / z}
            for k, v in chk.items():
                worst_m = max(worst_m, abs(v / core[k] - 1.0))
                rows[k].append(core[k])
            rows["family"].append(core["family"])
            rows["scale"].append(core["scale"])
        moments[name] = rows
    if worst_m > 1e-11:
        raise SystemExit("prior moments disagree by %.3e" % worst_m)

    # Conditional-distribution values from conditional_reference.R.
    parts = [load(os.path.join("conditional_parts", os.path.basename(f)))
             for f in sorted(glob.glob(os.path.join(HERE, "conditional_parts", "*.json")))]
    check = [p for p in parts if p["kind"] == "check"]
    if len(check) != 1:
        raise SystemExit("conditional_parts/check.json is missing")
    if check[0]["detail_vs_method_a_max_abs_difference"] > 1e-9:
        raise SystemExit("conditional_reference.R disagrees with method A")
    r_detail = {}
    for p in parts:
        if p["kind"] == "detail":
            r_detail.setdefault(p["case"], {})[p["prior"]] = p
    for cid, by_prior in r_detail.items():
        ps = spec["prior_sets"][[c for c in spec["cases"] if c["id"] == cid][0]["prior_set"]]
        rows = []
        for k, core in enumerate(ps["cores"], start=1):
            p = by_prior[k]
            assert p["family"] == core["family"] and p["scale"] == core["scale"]
            rows.append(p["values"])
        if cid in details:
            raise SystemExit("detail computed twice for " + cid)
        details[cid] = {"priors": rows}
    quantile_map = []
    worst_residual = 0.0
    for p in parts:
        if p["kind"] != "quantile_map":
            continue
        c = [x for x in spec["cases"] if x["id"] == p["case"]][0]
        worst_residual = max([worst_residual] + [q["max_residual_delta_cdf"] for q in p["priors"]])
        quantile_map.append({"case_id": p["case"], "nocc": c["nocc"], "prior_set": c["prior_set"],
                             "uniforms": p["uniforms"],
                             "priors": [{"prior": q["prior"], "family": q["family"], "scale": q["scale"],
                                         "log_s1": q["log_s1"], "log_s2": q["log_s2"],
                                         "atanh_rho": q["atanh_rho"]} for q in p["priors"]]})
    detail_source = {cid: ("conditional_reference.R" if cid in r_detail else "method A") for cid in details}

    doc = {
        "description": "Reference values for psyrat_gamma_difftrt_occ_marginal.m. See README.md.",
        "logm_definition": "log of the integral of the NORMALIZED prior times |Sigma|^(-nocc/2) exp(-trace(Sigma^-1 S)/2); the factor (2 pi)^(-nocc) is omitted",
        "accuracy": {
            "max_abs_diff_logm_methods_a_b": worst,
            "method_a_convergence_max_dlogm_double_panel_width":
                max(v["max_abs_dlogm_double_panel_width"] for v in A["convergence"].values()),
            "method_a_convergence_max_dlogm_wider_z_range":
                max(v["max_abs_dlogm_wider_z_range"] for v in A["convergence"].values()),
            "method_b_closed_form_largest_relative_difference":
                B["closed_form_check"]["largest_relative_difference"],
            "three_level_minus_method_a": [
                r["logm"] - [p["logm"] for p in A["cases"][r["case"]]["priors"]
                             if p["family"] == r["family"] and p["scale"] == r["scale"]][0]
                for r in B["three_level"]["rows"]],
            "prior_moments_max_relative_difference": worst_m,
            "conditional_reference_detail_vs_method_a_max_abs_difference":
                check[0]["detail_vs_method_a_max_abs_difference"],
            "conditional_reference_numerical_correlation_integral_vs_closed_form":
                check[0]["corr_num_vs_closed_form_max_relative_difference"],
            "quantile_map_max_residual_of_delta_distribution_function": worst_residual,
        },
        "prior_sets": prior_sets,
        "cases": cases,
        "details": details,
        "detail_source": detail_source,
        "quantile_map": quantile_map,
        "prior_moments": moments,
    }
    with open(os.path.join(HERE, "reference.json"), "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    print("wrote reference.json: %d cases, %d with detail, %d quantile maps; max |A-B| %.2e; moments %.2e"
          % (len(cases), len(details), len(quantile_map), worst, worst_m))


if __name__ == "__main__":
    main()
