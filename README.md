[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nofrizal05/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nofrizal05/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): classify an irregularly sampled vibration series and estimate when its baseline changed.

`main.py` (Python 3.13, standard library only) reads one JSON line
`{"timestamps": [...], "values": [...]}` from a `.in` file in
`MAKEFUN_INPUT_DIR` and writes `{"label": ..., "onset_time": ...}` to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data` (rules A/B/C from the brief).

## How it works

All analysis is done in log10 space, which is robust to daily/weekly cycles
and heavy-tailed noise:

1. **Floor split** — low readings logged while the machine is inactive are
   separated from active readings at the lowest log-gap whose lower side is
   far below the readings just above it and whose times overlap the active
   times (a very low cluster still counts as floor even without overlap).
2. **Glitch removal** — isolated readings far from agreeing neighbours are
   dropped from level analysis (they still count as active readings).
3. **Rules A/B** — fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
4. **Change search** — clean active readings are aggregated into blocks and
   the best 1-split (step/rise) and 2-split (spike) piecewise models are
   found by SSE, subject to the brief's confirmation requirements (≥6
   readings spanning ≥10 days before onset, ≥7 spanning ≥14 days after).
5. **Classification** — a spike needs an elevated middle with recovered ends;
   a sustained rise keeps climbing after the change; a step settles on a new
   plateau; otherwise rule C (2–5 elevated tail readings at the very end)
   or `no_change`.

Onset is refined to the first reading that sustains the new level (for a
step, walked back to where the ramp first left the old level).

## Verification

All 8 public dev examples pass the competition's own checker
(`examples/reference/checker/main.ts`): 8/8, including the onset estimates
(dev-1 `sustained_rise` 42.0869, dev-4 `step_stable` 74.088, dev-6
`step_stable` 50.385, dev-7 `spike_recovery` 38.7081).

## License

MIT — see [LICENSE](LICENSE).
