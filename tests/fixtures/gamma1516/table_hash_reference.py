"""Known-answer value for PsyRATGamma1516Generator.tableHash.

    python3 -I tests/fixtures/gamma1516/table_hash_reference.py

Purpose: tests/TestGamma1516Generator.m compares the MATLAB hash of a small,
typed table with the value printed here, computed apart from MATLAB. The
serialization is the one the helper documents: for every column, in table
order, the column name and a line feed; then, for a text column, its values
joined by line feeds and one more line feed; for a numeric column, every value
as an 8-byte little-endian IEEE 754 double. SHA-256 of the whole.
"""
import hashlib
import struct

columns = [
    ("id", ["P001", "P002"]),
    ("meas", [1.5, 2.25]),
    ("event", ["E1", "E2"]),
    ("time", ["O01", "O01"]),
    ("dim1", [-0.5, 0.5]),
]
data = b""
for name, values in columns:
    data += name.encode("ascii") + b"\n"
    if isinstance(values[0], str):
        data += "\n".join(values).encode("ascii") + b"\n"
    else:
        data += struct.pack("<%dd" % len(values), *values)
print(hashlib.sha256(data).hexdigest())
