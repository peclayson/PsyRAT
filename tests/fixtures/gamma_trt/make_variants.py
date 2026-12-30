#!/usr/bin/env python3
"""Programs that check_equivalence.py compares, written from this repository and compiled.

usage: make_variants.py CMDSTAN BUILDDIR [MODEL ...]

For each model (g10u g10n g10p g10f g18 g1516; these six by default) from the received program in this
folder and the golden of the same name in tests/golden/stan:
  MODEL_src, MODEL_src_prior   the received program, with and without its likelihood
  MODEL_cc, MODEL_cc_prior     the rewritten program (the golden), likewise
  MODEL_cc_probe               the rewritten program without its likelihood that also reports the
                               linear predictor, copied word for word from its model block
A final t (g1516t) takes the threaded golden: MODELt_cc, MODELt_cc_prior and MODELt_cc_probe, compiled
with threads. They are compared with MODEL_src and MODEL_src_prior, so name both, as in "g1516 g1516t".
"""
import pathlib
import re
import subprocess
import sys

GOLDEN = dict(g10u="ic_gamma_ls_diff_trt", g10n="ic_gamma_diff_trt", g10p="ic_gamma_diff_trt_copula",
              g10f="ic_gamma_diff_trt_copula_fixnu", g18="gamma18_shared_shape", g1516="dynrel_gamma_ls_diff_trt_onefacet")
LIKELIHOOD = re.compile(r"^// likelihood including all constants.*?(?=^\}\n(?:generated quantities|\Z))", re.M | re.S)
START = "mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];\n"
STOP = "  mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];\n}\n"


def without_likelihood(text):
    new, n = LIKELIHOOD.subn("// likelihood removed: prior-only program for the equivalence check\n", text)
    if n != 1:
        raise SystemExit("The likelihood statement was not found once.")
    return new


def probe(prior, model):
    if prior.count("\n" + START) != 1 or prior.count("\n" + STOP) != 1:        # g1516 has an indented copy besides
        raise SystemExit("The linear predictor was not found once.")
    predictor = prior[prior.index("\n" + START) + 1:prior.index("\n" + STOP) + 1 + len(STOP)]
    q = 4 if "vector<lower=0>[4] sd_id_unit;" in prior else 2
    more = f"vector[2] probe_b_disp = {'b_sigma' if model in ('g10u', 'g1516') else 'b_nu'};\n" if q == 4 else ""
    more += "matrix[KDIM,2] probe_b_dim = b_dim;\n" if model == "g18" else ""
    block = ("vector[NOBS] probe_eta1;\nvector[NOBS] probe_eta2;\n"
             f"matrix[NSUB,{q}] probe_person = total_person;\n{more}"
             "{\nvector[NOBS] mu1;\nvector[NOBS] mu2;\nreal level_log_prior = 0;\n"
             f"{predictor}probe_eta1 = mu1;\nprobe_eta2 = mu2;\n}}\n")
    return prior[:prior.rstrip().rfind("}")] + block + "}\n"


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    cmdstan, build = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2]).resolve()
    here = pathlib.Path(__file__).resolve().parent
    build.mkdir(parents=True, exist_ok=True)
    targets = {"": [], "STAN_THREADS=true": []}
    for name in sys.argv[3:] or GOLDEN:
        threaded = name not in GOLDEN and name.endswith("t")
        model = name[:-1] if threaded else name
        source = (here / f"{GOLDEN[model]}.stan").read_text()
        cell = (here.parents[1] / "golden" / "stan" / f"{GOLDEN[model]}{'__threaded' * threaded}.stan").read_text()
        prior = without_likelihood(cell)
        texts = dict(cc=cell, cc_prior=prior, cc_probe=probe(prior, model))
        if not threaded:
            texts.update(src=source, src_prior=without_likelihood(source))
        for form, text in texts.items():
            (build / f"{name}_{form}.stan").write_text(text)
            targets["STAN_THREADS=true" * threaded].append(str(build / f"{name}_{form}"))
    for option, names in targets.items():
        if names and str(sys.argv[1]) != "-":       # "-" writes the texts only
            subprocess.run(["make", "-C", str(cmdstan), "-j8", *option.split(), *names], check=True)


if __name__ == "__main__":
    main()
