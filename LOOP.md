# Searching for polymers that meet the goal

This page describes how version 2 searches for hydrogen-rich, heat-resistant polymers, and how the methods will be compared. It was written before any full search was run.

> **Status:** the search code is written and tested on small samples. The full searches have not been run, and there are no results yet.

## The question

Does a generator that learns from its own best polymers find more polymers that meet the goal than simpler methods do? The goal is at least 8% hydrogen and a Tg of at least 200 °C.

## The methods

Each method writes 20,000 strings per seed, in 10 rounds of 2,000, with three seeds.

| Method | How it writes polymers | Learns after each round |
|---|---|---|
| `random_pi1m` | Random picks from PI1M | No |
| `generator_plain` | The [generator](GENERATOR.md), with no request | No |
| `conditioning` | The generator, asked for 9% hydrogen and 230 °C | No |
| `loop` | The generator, with no request | Yes |
| `conditioning_loop` | The generator, asked for 9% hydrogen and 230 °C | Yes |
| `genetic` | Hand-written edits that join and change the best polymers so far | Yes |

The genetic method follows the kinds of edit in [Jensen, 2019](https://doi.org/10.1039/C8SC05372C). It starts from the best of the same labelled PI1M polymers that the generator was trained on, so neither has seen more data than the other.

## What one round does

1. Write 2,000 strings. Nothing is redrawn or removed.
2. Predict Tg with the steering model and calculate hydrogen content exactly.
3. Choose the 100 best polymers so far.
4. Train the generator briefly on those 100, mixed with 100 ordinary PI1M polymers so it doesn't forget how to write. The genetic method uses its 100 as parents instead.

The Tg model never changes during a search, because there are no new measurements to learn from.

### How the best are chosen

- They have at least 8% hydrogen.
- They are ranked by a **cautious Tg**: the low end of the 90% range of the steering model's prediction. The range is widened as described in [TG_MODEL.md](TG_MODEL.md).
- Already measured polymers, repeats and near-copies (similarity of 0.6 or more) are skipped.

The rule is defined once, in `src/polyshield/scoring.py`, and every method that learns uses it.

## How the methods will be compared

- **Main result:** the share of all 20,000 strings that are different, not already measured, and meet the goal according to the judge model. Unusable and repeated strings stay in the total.
- **Also reported:** how many hits are missing from PI1M, how many are similar to a measured polymer, hits in the order they were written, and every seed separately.
- **The judge model is never used during a search.** It runs once, on the finished searches.
- **Reference:** picking the best of PI1M with the same scoring rule.

## Running it

```bash
uv run python -m polyshield.loop mac_version conditioning_loop 0   # one method, one seed
```

Each round is saved, so a search can be stopped and resumed.
