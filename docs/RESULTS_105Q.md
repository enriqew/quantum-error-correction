# The 105-qubit surface code: every decoder on the same shots

Run 2026-11-25: 420 experiments × 2 priors × plain and correlated matching = 1,680 decodes of
50,000 shots, 15 processes, 24 minutes wall time, 6.0 hours of CPU, no failures. Twelve tasks
picked at random and decoded again gave identical predictions, sha256 for sha256.

Error per cycle (× 10⁻³) and Λ, fitted as in the paper (`docs/PHASE0.md`), best decoder first:

| Decoder | Prior | ε3 | ε5 | ε7 | Λ |
|---|---|---|---|---|---|
| Libra (Google) | RL optimized | 7.116 ± 0.063 | 3.494 ± 0.040 | 1.711 ± 0.034 | 2.038 ± 0.020 |
| Harmony (Google) | RL optimized | 7.282 ± 0.064 | 3.857 ± 0.043 | 2.060 ± 0.038 | 1.882 ± 0.017 |
| Correlated matching (Google) | RL optimized | 7.578 ± 0.067 | 4.023 ± 0.046 | 2.093 ± 0.043 | 1.896 ± 0.019 |
| Harmony (Google) | SI1000 | 7.802 ± 0.065 | 4.095 ± 0.043 | 2.152 ± 0.040 | 1.905 ± 0.017 |
| **PyMatching, correlated** | RL optimized | 8.070 ± 0.069 | 4.233 ± 0.048 | 2.211 ± 0.042 | 1.909 ± 0.018 |
| Correlated matching (Google) | SI1000 | 8.351 ± 0.070 | 4.411 ± 0.047 | 2.287 ± 0.046 | 1.905 ± 0.018 |
| **PyMatching, correlated** | SI1000 | 8.904 ± 0.071 | 4.482 ± 0.048 | 2.335 ± 0.045 | 1.964 ± 0.018 |
| **PyMatching** | RL optimized | 9.878 ± 0.089 | 6.602 ± 0.078 | 4.246 ± 0.084 | 1.517 ± 0.015 |
| **PyMatching** | SI1000 | 10.300 ± 0.091 | 6.820 ± 0.076 | 4.347 ± 0.085 | 1.530 ± 0.015 |

The paper's neural network decoder, whose predictions are not in the archive, reports ε7 = 1.43 ×
10⁻³ and Λ = 2.14 (Table S1).

**What it says**

- Every decoder is below threshold: Λ is above 1 for all nine, by more than 25 standard errors.
- Open source correlated matching with Google's RL prior lands at ε7 = 0.221%, 6% above Google's own
  correlated matching with the same prior (0.209%) and 29% above Libra (0.171%).
- Plain matching pays most: ε7 = 0.425%, about twice the correlated version, and Λ falls to 1.52.
  The code is XZZX, where Y errors set off X and Z type detectors together; matching that ignores
  that correlation reads one error as two.
- The prior matters less than the decoder: RL against SI1000 moves ε7 by 2 to 9% for each decoder.

**Throughput**, shots per CPU second over the whole archive: plain PyMatching 7,820, correlated
2,590. Correlated matching costs three times as much for half the logical errors.
