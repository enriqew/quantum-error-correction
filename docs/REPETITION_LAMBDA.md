# Repetition code Λ: what has been ruled out

The paper gives Λx = 8.27 ± 0.02 and Λz = 8.55 ± 0.02, fitted over d = 5 to 11, from codes cut out
of the distance-29 chain and decoded with minimum-weight perfect matching. The first 15 samples
of this pipeline's run, all in the X basis (`X/sample_00` to `X/sample_14`), give Λx = 7.84.

Two causes were tested on 2026-11-26 on `X/sample_05`, 100,000 shots of 1,000 cycles:

| Run | ε5 | ε11 | Λx |
|---|---|---|---|
| 3 cuts per distance, SI1000 prior (the pipeline's run) | 1.826 × 10⁻⁴ | 4.135 × 10⁻⁷ | 7.59 |
| 3 cuts, Google's RL optimized prior cut to each code | 1.675 × 10⁻⁴ | 3.802 × 10⁻⁷ | 7.57 |
| every possible cut (88 from d5 to d11), SI1000 | 1.859 × 10⁻⁴ | 4.234 × 10⁻⁷ | 7.61 |

**The prior.** Google ships one error model for the whole chain. It is cut to a code by keeping the
detectors whose measure qubit lies inside the cut and flipping a mechanism's observable when it sets
off an odd number of detectors to the right of the cut (the cut's observable is its last data
qubit; the chain's is the chain's last). No mechanism is lost. It lowers ε by 8 to 10% at every
distance alike, so Λ does not move. `scripts/compare_cut_priors.py`.

**Which cuts.** Error varies along the chain: at distance 5 one cut fails 2.8 times as often as
another. Three cuts against all of them change Λ by 0.02. `scripts/compare_cut_choice.py`.

Still open: drift across the run. The samples were acquired one after another over 5.5 hours, and
the paper fits all 100 of each basis. The full run answers it.
