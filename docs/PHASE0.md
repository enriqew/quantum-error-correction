# Phase 0: what the data holds and what to land on

Checked 2026-11-24 against the downloaded archive, its README and arXiv `2408.13687v1`.

## The archive

`google_105Q_surface_code_d3_d5_d7.zip`, 5,716,907,033 bytes, md5
`21fa6ad35b395d838ebcdbc92e364a12`, equal to the Zenodo record's. 9,959 entries.

**Layout:** `<patch>/<basis>/r<rounds>/`, one directory per experiment.

| Level | Values |
|---|---|
| Patch | `d<distance>_at_q<row>_<col>`, named after its centre qubit. 9 patches at d3, 4 at d5, 1 at d7 |
| Basis | `X` and `Z` (arbitrary labels: the code is XZZX; the protected observable is in `circuit_ideal.stim`) |
| Rounds | 1, 10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250 |

That is 14 patches × 2 bases × 15 round counts = **420 experiments, 50,000 shots each, 21,000,000
shots**. The largest file is d7's 250-round `measurements.b8`, 75,350,000 bytes.

**Per experiment:**

| File | Holds |
|---|---|
| `metadata.json` | basis, distance, rounds, shots, data and measure qubit coordinates |
| `circuit_ideal.stim` | the circuit with its detector and observable annotations |
| `circuit_noisy_si1000.stim` | the same with the SI1000 noise model |
| `measurements.b8`, `sweep_bits.b8` | raw device output and data qubit initialisation |
| `detection_events.b8`, `obs_flips_actual.b8` | derived from the two above by `stim m2d`; what a decoder reads and must predict |
| `decoding_results/<pathway>/` | `error_model.dem` and `obs_flips_predicted.b8` for each of Google's decoders |

All `.b8` files are byte aligned per shot, bits little endian. Bits per shot come from the circuit:
detectors for detection events, observables (always 1) for flips.

**Google's decoding pathways included:**

| Pathway | Experiments |
|---|---|
| `correlated_matching_decoder_with_si1000_prior` | 420 |
| `correlated_matching_decoder_with_rl_optimized_prior` | 420 |
| `harmony_decoder_with_si1000_prior` | 420 |
| `harmony_decoder_with_rl_optimized_prior` | 420 |
| `libra_decoder_with_rl_optimized_prior` | 364: none at 1 or 13 rounds |

The RL prior was optimised on the 13-round d3 and d5 data, which explains Libra's absence there.

## Consequences for the plan

1. **Detector error models are included.** Phase 2b (estimating them from correlations) is dropped.
2. **The headline is not reproducible from this archive.** 0.143% ± 0.003% (Λ = 2.14 ± 0.02) comes
   from the neural network decoder (paper, section II), whose predictions are not in the archive.
   The paper's other decoder, "a harmonized ensemble of correlated minimum-weight perfect matching
   decoders augmented with matching synthesis", gives **ε7 = (1.71 ± 0.03) × 10⁻³ and Λ = 2.04 ±
   0.02**. That is the Libra pathway (README: Libra ensembles 51 correlated matching decoders; its
   reference is the matching synthesis paper).
3. **Validation splits in two**, and neither needs a tolerance chosen by this project:
   - **The analysis.** Libra's own predictions, fitted by this pipeline, must give the paper's ε7 and
     Λ within their stated uncertainty. A miss is a reading or fitting bug, not a decoder question.
   - **The open decoder.** PyMatching with Google's own `error_model.dem` (both priors) is measured
     against correlated matching, Harmony and Libra on the same shots. The gap is a result.

## The fit, from the paper

- **Per experiment:** `p_L` is the fraction of shots where predicted and actual flips differ.
  Section VI.2: `p_L = ½(1 − (1 − 2ε_d)^t)`.
- **Per code and basis:** ε_d is fitted over rounds up to 250, each code and basis separately (Fig. 1c
  caption), then averaged over X and Z.
- **Per distance:** the mean over the 9 d3 and the 4 d5 patches of their separate fits (Fig. 1d
  caption).
- **Λ:** linear regression of `ln ε_d` on `(d + 1) / 2`, weighted by the uncertainty of each ε_d;
  slope `m = −ln Λ`, `Λ = e^(−m)`, `δΛ = e^(−m) δm` (section VI.1).
- **Uncertainty per point:** binomial, propagated.

**Still to confirm before phase 4** (the part of the paper read so far did not state them verbatim):
which round counts the fit excludes (1 and 13 are likely, since 13 trained the prior), the exact fit
model per code, and the ε3 and ε5 values per decoder in the supplement's Table S1.

## The repetition code (phase 5)

`google_72Q_repetition_code_d29.zip`, 65,033,044,069 bytes, md5 `12c2cc1e5a924c273342b2cb5654394d`,
equal to the record's (checked 2026-11-25). 2,406 entries.

**Layout:** `<basis>/sample_<nn>/`, 100 samples per basis, acquired one after another. Every sample
is distance 29, 1,000 cycles, 100,000 shots: 10⁷ shots per basis, 2 × 10⁷ in all, the paper's
count. Same files per sample as the surface code archive, plus `qubit_order`, the chain's qubits in
order, in `metadata.json`.

**One decoding pathway**, in all 200 samples: `MWPM_decoder_with_RL_optimized_prior`, minimum-weight
perfect matching with a prior trained on 10⁴ shots of `X/sample_00` and `Z/sample_00`. Those
samples are the training data and are treated apart.

**Members are deflate-compressed.** A sample's `detection_events.b8` is 350,700,000 bytes unpacked
and 116,422,152 in the zip: 200 of them make 70 GB of detection events, more than the archive.
Reading them sample by sample out of the zip, never unpacked to disk, is required, not a choice.

**Only distance 29 is in the archive.** The paper's Λ = 8.4 ± 0.1 is fitted over d = 5 to 11, and
its floor near 10⁻¹⁰ appears from d = 15, so the smaller codes come from subsampling the d29 chain:
a run of consecutive data qubits and the measure qubits between them is a smaller repetition code
on the same shots. Building those sub-codes, their detection events and their error models is
phase 5's main work, and how the paper chose its sub-chains is to read in its supplement first.

**From the paper, section IV:** decoded with minimum-weight perfect matching. Λ = 8.4 ± 0.1 over
d = 5 to 11 (Λx = 8.27 ± 0.02, Λz = 8.55 ± 0.02), an apparent logical error floor near 10⁻¹⁰ from
d = 15, attributed to six large error bursts in the run.
