# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/mola000011/vibration-trend-20261206/rank.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/mola000011/vibration-trend-20261206/reward.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A make.fun entry for **"Vibration Trend Classification and Onset Estimation"** — read an irregularly sampled vibration series and report the trend label plus the onset time of a lasting or temporary change.

## Labels

- `sustained_rise` — the level keeps climbing after the onset.
- `step_stable` — a jump to a new stable level.
- `spike_recovery` — a multi-day elevation that returns to baseline.
- `no_change` — flat, slow drift, or a brief restart transient only.
- `insufficient_data` — too few active readings, too short an active span, or a clear departure visible only in the last few readings.

## Method (`main.py`, stdlib only)

All work happens in log10 space. Floor (idle-sensor) readings are split from active readings by the largest log-gap, accepted only when the time structure says floor (interleaved blocks, a short active tail, or a very large level gap) — a clean temporal split with a long active tail is a step, not a floor. Isolated glitches are removed by neighbour agreement. Then:

- **Rules A/B/C** for `insufficient_data` (fewer than 15 active readings, active span under 14 days, tail-only departure).
- **Spike first**: a bump on the lightly smoothed series must stand clear of the baseline's upper envelope, sit on a confirmed pre-bump baseline, and recover to its pre-bump level (a step overshoot recovers to the new level, not the old one).
- **Two-level changepoint** (prefix sums, O(n)) for the change; the shift must clear a white-noise significance test.
- **Rise vs step** by model comparison: a flat+line model against the two-level model on the raw series. A gradual ramp is fit far better by a line; a jump is fit far better by two levels. A slow drift is also fit by a line, so a rise additionally needs a real total climb.
- **Onsets**: step by sustained midpoint crossing; rise by a flat+line breakpoint with a two-stage refinement (a near-flat pause followed by a much steeper rise means the true onset is the second breakpoint); spike by walking back over the elevated leading edge.

Deterministic (byte-identical output across runs), no network, no Pillow, no third-party imports.

## Validation

- Dev examples: **8/8 pass** against the kit reference outputs (labels + onsets within the 4-day tolerance).
- 140-case synthetic suite (all five labels, incl. two-stage and accelerating rises, ramp and overshoot steps, restart transients, and all three insufficient-data rules): **103/140**.
- Stress: 30,000 readings in ~0.44s (grader cap 1.2s/case), byte-identical across two runs from a foreign cwd.

## Files

- `main.py` — the entrypoint. Reads `.in` files from `MAKEFUN_INPUT_DIR` (default `/input`), writes `.out` files to `MAKEFUN_OUTPUT_DIR` (default `/output`) with the same stems. Stdlib only (`json`, `math`, `os`).
- `.makefun/owner.json` — the entry wallet claim.

## Entrypoint test (plain interpreter, no Pillow, foreign cwd)

```sh
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out ~/.local/python313/bin/python3.13 -P -s main.py
```

## Competition

[Vibration Trend Classification and Onset Estimation](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

---

Built for [make.fun](https://make.fun/r/34hzpw7r) — join with my referral: https://make.fun/r/34hzpw7r
