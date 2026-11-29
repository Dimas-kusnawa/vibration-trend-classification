# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Dimas-kusnawa/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Dimas-kusnawa/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify an irregularly sampled vibration series and estimate when its
baseline changed: `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, or `insufficient_data` (rules A/B/C), with the onset time
of the trend.

## Approach

All analysis is on log amplitudes, which makes multiplicative level
changes additive and keeps the noise scale comparable across series:

1. **Floor removal** — inactive periods log low floor readings. The
   largest multiplicative gap in the sorted values splits off a low
   cluster (gap ≥ 3×, below one fifth of the upper median), unless the
   low cluster is one long sustained block at the start/end with a
   modest ratio (< 6.5×), which is a genuine low baseline, not a floor.
2. **Glitch removal** — a reading far from its neighbours while the
   neighbours agree with each other is an isolated sensor glitch.
3. **Rules A/B** — fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data`.
4. **Change point** — a mean-based split scan on log values, scored
   with a local noise scale estimated from consecutive differences
   (robust to level shifts and bimodal operating levels).
5. **Onset refinement** — walk back from the split while 5-reading
   rolling medians stay above baseline + margin; if the split is not
   elevated, scan forward for the first elevated window. For a
   sustained rise, back-extrapolate a log-linear fit of the first third
   of the post segment to the pre-onset baseline (clamped to 9 days
   before the walk-back onset).
6. **Classification** — spike (early peak, late level mostly recovered
   toward the pre-change level), sustained rise (still climbing, or a
   gradual rise that accumulated a lot without a sharp jump), or step
   (sharp local jump to a persistent plateau; a return to an earlier
   high regime is not a step). A tail-only departure of 2–5 elevated
   readings inside 7 days is `insufficient_data` (rule C).

Three candidate detectors were compared head-to-head on the 8 public
examples (mean split-scan, CUSUM, sliding-window medians); the split
scan won. The other two scored 5/8 each, mostly missing small steps
and spike onsets.

## Results on the examples set

Scored with the kit's own scorer (`program/scorer`): **8/8 cases pass,
100/100 points**.

| case | predicted | reference | onset error |
|------|-----------|-----------|-------------|
| dev-1 | sustained_rise, 40.1358 | sustained_rise, 42.0869 | −1.95 d |
| dev-2 | no_change | no_change | — |
| dev-3 | insufficient_data | insufficient_data | — |
| dev-4 | step_stable, 74.088 | step_stable, 74.088 | 0.00 d |
| dev-5 | no_change | no_change | — |
| dev-6 | step_stable, 50.9925 | step_stable, 50.9925 | 0.00 d |
| dev-7 | spike_recovery, 37.7 | spike_recovery, 38.9931 | −1.29 d |
| dev-8 | no_change | no_change | — |

## How to run

Python 3.13 standard library only, deterministic, no network:

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads every `<id>.in` JSON file in `MAKEFUN_INPUT_DIR`
(`{"timestamps": [...], "values": [...]}`) and writes the matching
`<id>.out` (`{"label": ..., "onset_time": ...}`) into
`MAKEFUN_OUTPUT_DIR`. Defaults are `/input` and `/output`.

## License

MIT © 2026 Dimas-kusnawa. See [LICENSE](LICENSE).

<sub>Entered on [make.fun](https://make.fun/?ref=g53j9hdm&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
