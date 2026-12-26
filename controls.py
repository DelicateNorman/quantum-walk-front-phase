"""Reject malformed certificates, shifted centers and false peak heights."""

import json
from verify import check

data = json.load(open("peaks.json"))
bad = [None, [], data[0][:-1], [True] + data[0][1:], data[0][:2] + ["0"] + data[0][3:]]
for a, b, c, k, lo, hi in data:
    bad.extend(
        [
            [a, b, c, k, lo - 1, lo],
            [a, b, c, k, hi, hi + 1],
            [a, b, c, 7, lo, hi],
            [a, b, c, 16, lo, hi],
            [a, b, c, k, lo, lo],
            [6 * 10**15, b, c, k, lo, hi],
        ]
    )
    for i in range(3):
        row = [a, b, c, k, lo, hi]
        row[i] += 10**7
        bad.append(row)
for row in bad:
    try:
        check(row)
    except ValueError:
        continue
    raise ArithmeticError(row)
print(len(bad), "bad certificates rejected")
