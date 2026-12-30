"""Run the Python validator on a fit file that the MATLAB unit tests wrote.

    python3 validate_ignoring_test_seams.py <harness/scoring> <fit.json> [--config <scoring_config.json>]

Why this exists. A fit file made through a test seam of PsyRATGamma1516Driver carries
not_for_scoring = ["test_seam:<name>", ...], and the validator rejects such a file before
it reads anything else. That is right for a campaign, and it means that the files of
tests/TestGamma1516Driver.m can never show whether the REST of what the driver writes
(required keys, classes, the gated sets, the primary list of a remainder reading, the
formation of the derived column) is what the validator accepts.

What it does. It refuses unless EVERY reason in not_for_scoring begins with "test_seam:"
(a file kept out for check 3, an unverified column or a missing data hash stays out). It
then writes a copy of the metadata WITHOUT that key into a new folder beside the fit
file, links the draws file into it, validates the copy with the validator's own function
(fitfile.validate, hash and draws checked), prints the outcome, and removes the folder
again, whatever happened. No unmarked copy is left on disk.

The reading. The primary list is checked only when the configuration fixes it
(primary_quantities.status "fixed" with a remainder_reading). To check a file written
under a reading, pass --config with a configuration that fixes that reading.

The input is never written (review 20261126-144350-370318522, finding 10). The draws file
named by the metadata must be a plain base name (no folder part, not "." or "..") and must
differ from the base name of the JSON file; otherwise the file is refused before anything
is created. The copy of the metadata is created with exclusive-write mode ("x"), so that
opening it can never follow a link or a file that is already there.

Exit status: 0 valid, 1 rejected, 2 refused (a reason other than a test seam, a draws name
that is not a plain base name distinct from the JSON's, or usage).
"""
import json
import os
import shutil
import sys
import tempfile


def main(argv):
    if len(argv) not in (3, 5) or (len(argv) == 5 and argv[3] != "--config"):
        print(__doc__)
        return 2
    scoring, fit_json = argv[1], os.path.abspath(argv[2])
    cfg_path = argv[4] if len(argv) == 5 else None
    sys.path.insert(0, scoring)
    import config
    import fitfile
    loaded = config.load(cfg_path)
    cfg = loaded[0] if isinstance(loaded, tuple) else loaded
    with open(fit_json) as fh:
        meta = json.load(fh)
    reasons = meta.get("not_for_scoring")
    if reasons is not None:
        other = [r for r in reasons if not (isinstance(r, str) and r.startswith("test_seam:"))] \
            if isinstance(reasons, list) else [repr(reasons)]
        if other or not reasons:
            print("REFUSED: not_for_scoring holds a reason that is not a test seam: %s" % (other or reasons,))
            return 2
        del meta["not_for_scoring"]
    # The draws name, checked BEFORE anything is created: a plain base name, and not the
    # JSON's own base name (that would make the link and the metadata copy one path, and
    # writing the copy would follow the link and overwrite the input).
    draws = meta.get("draws") if isinstance(meta, dict) else None
    bin_name = draws.get("file") if isinstance(draws, dict) else None
    json_name = os.path.basename(fit_json)
    if not (isinstance(bin_name, str) and bin_name and bin_name not in (".", "..")
            and os.path.basename(bin_name) == bin_name and "/" not in bin_name and "\\" not in bin_name):
        print("REFUSED: draws.file is not a plain base name: %r" % (bin_name,))
        return 2
    if bin_name == json_name:
        print("REFUSED: draws.file names the fit file itself (%r); the draws file must have another name" % (bin_name,))
        return 2
    src_dir = os.path.dirname(fit_json)
    tmp = tempfile.mkdtemp(prefix="validator_copy_", dir=src_dir)
    try:
        try:
            os.symlink(os.path.join(src_dir, bin_name), os.path.join(tmp, bin_name))
        except OSError:
            os.link(os.path.join(src_dir, bin_name), os.path.join(tmp, bin_name))
        copy = os.path.join(tmp, json_name)
        # Exclusive-write mode: fails if anything (a file or a link) already has the name.
        with open(copy, "x") as fh:
            json.dump(meta, fh)
        try:
            fitfile.validate(copy, cfg)
        except fitfile.FitFileError as err:
            print("REJECTED (test seams set aside: %s): %s" % (", ".join(reasons or []), os.path.basename(fit_json)))
            for line in str(err).splitlines():
                print("  " + line)
            return 1
        gv = meta.get("generating_values", {})
        print("valid with the test seams set aside (%s): %s; generating values written %s, reading %r; "
              "primary list checked: %s"
              % (", ".join(reasons or ["none"]), os.path.basename(fit_json), gv.get("written"),
                 gv.get("remainder_reading"), cfg["primary_quantities"].get("status") == "fixed"))
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
