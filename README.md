# vibration-trend-solver

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hellboys87/vibration-trend-solver/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hellboys87/vibration-trend-solver/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A robust Python solver that classifies a vibration amplitude series and estimates
the onset of any change. It reads one JSON line per case and answers with a label
(`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`) plus an onset time in elapsed days (or `null`).

Method: log-space robust statistics throughout — inactive-floor detection,
run-aware glitch removal, an O(n) prefix-sum scan for the best standardised mean
shift, and classification from early/mid/late post-change medians and slope.
Onset is found by walking back from the clearly-elevated region to the last
baseline reading. Rules A/B/C for insufficient data (fewer than 15 active
readings, active span under 14 days, or a short elevated tail at the very end)
are applied first. Scores 8/8 (100/100 points) on the kit's public dev examples.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads every `.in` file in the input directory and writes the matching
`.out` file to the output directory. Python 3.13 standard library only, no
dependencies. Runs a 30,000-reading case in ~0.15 s (cap 1.2 s).
