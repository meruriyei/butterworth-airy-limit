# butterworth-airy-limit

Computation scripts and stored numerical results for the paper
“The limiting step-response overshoot of high-order Butterworth filters”.

The step response of the Butterworth low-pass filter of order n, centred at the zero-frequency group delay 1/sin(π/(2n)) and rescaled in time by [sin(3π/(2n))]^(−1/3), converges uniformly to the integral of the Airy function; the overshoot tends to 27.435 %. These scripts compute the finite-order responses and the numbers, tables and figures quoted in the paper.

## Contents

- `计算/core.py` — the two numerical methods for step responses (midpoint rule on the Fourier integral; partial fractions in multiple precision) and the Airy front
- `计算/constants.py` — limiting constants to 40 digits
- `计算/run_all.py` — validation tests, Butterworth orders 2–4096, cascades of identical stages, wave shapes for the figures
- `计算/make_figs.py`, `计算/paper_numbers.py` — figures, tables and LaTeX number macros from the stored results; `paper_numbers.py --strict` also checks the qualitative statements of the text and the validation tolerances
- `计算/结果/*.json` — stored results

## Reproduce

Requires python3 with numpy, scipy, mpmath and matplotlib.

```
cd 计算
python3 constants.py
python3 -u run_all.py          # about one minute
python3 make_figs.py
python3 paper_numbers.py --strict
```

The last two commands write the figures, tables and `numbers.tex` to `论文/` (created next to `计算/`).
