"""Compare the names and classes of a fit file written by PsyRATGamma1516Driver with the
class list of the scoring configuration (scoring_config.json, quantity_classes).

    python3 check_fit_classes.py <folder of the scoring tools> <fit.json>

For every quantity of the file it reports a name that no pattern covers, a name that more
than one pattern covers, and a class that differs from the configured one. The list in the
configuration was copied from the production sources by reading them; a fit file holds the
names and classes the gate actually produced, so this is the comparison to make before the
list is fixed in the pre-check record. Exit status 0 when nothing is reported.
"""
import json
import os
import re
import sys

scoring, fit = sys.argv[1], sys.argv[2]
cfg = json.load(open(os.path.join(scoring, "scoring_config.json")))
qc = cfg["quantity_classes"]
meta = json.load(open(fit))
problems = []
counts = {}
for q in meta["quantities"]:
    name, cls = q["name"], q["class"]
    if name in qc.get("names", {}):
        want = [qc["names"][name]]
    else:
        want = [c for p, c in qc["patterns"] if re.fullmatch(p, name)]
    gated = q["in15"] or q["in16"] or q["primary15"] or q["primary16"]
    counts[cls] = counts.get(cls, 0) + 1
    if len(want) == 0:
        problems.append("%s (class %s%s): no entry covers it" % (name, cls, "" if gated else ", not gated"))
    elif len(want) > 1:
        problems.append("%s: covered by %d entries" % (name, len(want)))
    elif want[0] != cls:
        problems.append("%s: class %s in the file, %s in the configuration" % (name, cls, want[0]))
print("%d quantities (%s); class list status: %s" % (len(meta["quantities"]),
      ", ".join("%d %s" % (v, k) for k, v in sorted(counts.items())), qc["status"]))
for p in problems:
    print("  - " + p)
print("nothing to report" if not problems else "%d problem(s)" % len(problems))
sys.exit(1 if problems else 0)
