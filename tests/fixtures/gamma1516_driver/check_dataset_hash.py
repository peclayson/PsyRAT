"""Recompute the data hash of a dataset.csv written by PsyRATGamma1516Driver, with the
reference of the scoring tools (datahash.py).

    python3 check_dataset_hash.py <folder of the scoring tools> <dataset.csv>

Prints the SHA-256. It must equal data_sha256 of generate_result.json (or run_result.json)
in the same folder. The scores are taken from the file as text and parsed; datahash prints
them again with "%.6e", so this also shows that seven significant digits survive the file.
"""
import csv
import sys

sys.path.insert(0, sys.argv[1])
import datahash  # noqa: E402

cols = {k: [] for k in ("participant", "occasion", "event", "trial", "meas")}
with open(sys.argv[2], newline="") as fh:
    for row in csv.DictReader(fh):
        for k in ("participant", "occasion", "event", "trial"):
            cols[k].append(int(row[k]))
        cols["meas"].append(float(row["meas"]))
print(datahash.data_sha256(cols["participant"], cols["occasion"], cols["event"], cols["trial"], cols["meas"]))
