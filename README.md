# Optimal distant transfer in a quantum walk

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [TeX source](proof.tex) · [Numerical slices](peaks.png).

The open question asks whether an asymptotically optimal walk must have relative hopping phase equal to a quarter turn modulo half turns up to little-o of the inverse distance to the three-fifths power. Sections 2–5 derive a canonical integral governing optimal transfer. Sections 6–7 prove that its nonzero local maxima have nonsingular curvature and four real stationary points of the phase. Sections 8–9 certify examples and bound the region still requiring a global comparison.

## Reproduction

Run `sh run.sh` with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1 as tested. Compare the results with [output.txt](output.txt). Optional plotting uses Matplotlib 3.11.2 with `python3 -B figure.py`. Rebuild the note with `latexmk -pdf proof.tex` using TeX Live including newtx.

- `verify.py` applies a 172-bit complex-ball trapezoidal rule, a negative-definiteness test and a contraction to the three local peaks.
- `direct.py` independently integrates on two rotated rays. It also compares the finite lattice amplitudes by a uniform Fourier sum and a generalized Bessel expansion at four distances for each of the three fixed controls.
- `controls.py` exercises 32 rejection cases including shifted coordinates and false height brackets.

## Peak certificates

Use `python3 -B verify.py peaks.json` with the bundled file or replace it by a JSON list containing one to 32 integer rows of the form

```
[a, b, c, k, lo, hi]
```

Divide the first three entries by 10^15 to get the center. The coordinate radius is 10^(−k) with k from 8 through 15. The box must be contained strictly in |a| < 6, |b| < 3 and |c| < 3 in real units. The claimed strict interval for 10^12 times the stationary intensity is (lo,hi) with positive lo, hi at most 10^12 and width at most 1000.

Acceptance proves existence of a unique stationary point in the specified box, strict negative curvature there and the indicated height bracket. The checker can be inconclusive for other true claims. No coded check establishes global optimality.

The output of direct.py divides the probability by ε² and the phase defect by ε³ where ε=(6/n)^(1/5). Those comparisons are floating-point diagnostics.

## Scope

See the [audit](audit.md), [development notes](log.md) and [selected timestamped excerpts](actions.jsonl). The open comparison includes the possibility of an asymmetric tie with the best symmetric peak.
