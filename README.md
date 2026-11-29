[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/its-kinan/makefun-vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/its-kinan/makefun-vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.13, stdlib only) classifies a vibration amplitude series
and estimates the onset of any change. It reads one JSON line per case from
`MAKEFUN_INPUT_DIR/<id>.in` (`timestamps`, `values`) and writes one JSON line
to `MAKEFUN_OUTPUT_DIR/<id>.out` (`label`, `onset_time`).

## Method

1. **Inactive floor removal.** A 1-D 2-means split on log values separates
   the low inactive-floor cluster from active readings, accepted only when
   the centres are far apart and the clusters do not touch — so unimodal
   series and continuous rises are never split.
2. **Insufficient-data gate first (rules A/B/C).** Fewer than 15 active
   readings, or an active span under 14 days, is `insufficient_data`
   regardless of shape. A clear upward departure only at the very end,
   with 2–5 elevated readings and under 7 days from the departure
   midpoint to the last reading, is also `insufficient_data` (rule C),
   unless the tail merely returns to an earlier high regime.
3. **Change detection.** Baseline = lower quartile of log values; noise
   scale from successive differences. The earliest departure whose
   smoothed log level exceeds baseline + threshold, stays elevated in
   the next 7 readings, and is still elevated 4–10 readings later is
   the candidate onset — restart transients and isolated glitches fail
   the persistence checks, and candidates with fewer than 6 pre-onset
   readings spanning under 10 days are skipped. Onset is the midpoint
   of the bracketing active readings (inside the bracketing interval,
   so it survives onset-across-a-gap cases).
4. **Classification.** Early (first 14 days) vs late segment medians:
   early elevation with late level mostly recovered is
   `spike_recovery`; a late level still climbing well past the early
   level is `sustained_rise`; otherwise a persistent plateau is
   `step_stable`; no sustained departure is `no_change`.

Deterministic, no network, no randomness; O(n log n), ~50 ms per dev case
(1.2 s cap), including n = 30,000.

## Verification

- `grade-local` (process driver): **8/8 dev examples, 100/100 points**,
  L1 regrade reproduced byte for byte.
- Two runs over all 8 dev examples produce byte-identical outputs.
- 10 synthetic stress cases (step, spike, rise, rule A/B/C, gap step,
  restart transient, isolated glitch, n = 30,000) all classified correctly.
