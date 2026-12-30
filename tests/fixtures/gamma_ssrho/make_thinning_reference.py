"""Reference for the thinning rule of Gamma design 21.

The frozen method keeps the saved iterations

    numpy.linspace(1, saved, count, dtype=int)

of each chain (32 on the first attempt, 64 on the retry). This script writes
what NumPy returns, so the toolbox function psyrat_gamma_ssrho_thin can be
compared with NumPy itself and not with a description of it.

Output (CSV on standard output):
  kind=version  the NumPy version that produced the values
  kind=case     one row per kept iteration of four cases the method reaches
  kind=sweep    SHA-256 of the text of every selection for saved = 64..2000
                and count in (32, 64); one line per case, written as
                "<saved>,<count>:<i1>,<i2>,...,<in>" and ended by a line feed

Run: python3 make_thinning_reference.py > thinning_reference.csv
"""
import hashlib

import numpy as np

CASES = [(500, 32), (1000, 32), (500, 64), (1000, 64)]

print('kind,saved,count,position,value')
print(f'version,0,0,0,{np.__version__}')
for saved, count in CASES:
    for position, value in enumerate(np.linspace(1, saved, count, dtype=int), 1):
        print(f'case,{saved},{count},{position},{int(value)}')
digest = hashlib.sha256()
lines = 0
for saved in range(64, 2001):
    for count in (32, 64):
        kept = np.linspace(1, saved, count, dtype=int)
        digest.update((f'{saved},{count}:' + ','.join(str(int(v)) for v in kept) + '\n').encode())
        lines += 1
print(f'sweep,64,2000,{lines},{digest.hexdigest()}')
