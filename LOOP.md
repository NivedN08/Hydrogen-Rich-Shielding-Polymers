# Searching for polymers that meet the goal

This page describes how version 2 searches for hydrogen-rich, heat-resistant polymers, and how the methods will be compared. The rules were fixed before any full search was run.

> **Status:** the search and scoring code is written and tested on small samples. The full searches have not been run, and there are no results yet.

## The question

Does a generator that learns from its own best polymers find more polymers that meet the goal than simpler methods do? The goal is at least 8% hydrogen and a Tg of at least 200 °C. A third goal, at least 20% aromatic atoms, is a rough proxy for radiation tolerance. It is not a damage measurement.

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

A polymer can be chosen only if it:

- has at least 8% hydrogen,
- is **familiar**: a similarity of at least 0.3 to a polymer the steering model learned from,
- is **feasible**, as described below,
- is not already measured, a repeat, or a near-copy of a better one (similarity of 0.6 or more).

Those left are ranked by a **cautious Tg**: the low end of the 90% range of the steering model's prediction. The range is widened as described in [TG_MODEL.md](TG_MODEL.md).

Familiar does not mean known. It keeps the search where the Tg model has some support: in tests on measured polymers, high predictions for unfamiliar ones were often wrong. In short trials, the cautious Tg alone still chose mostly unfamiliar polymers, which is why this rule was added.

The rule is defined once, in `src/polyshield/scoring.py`, and every method that learns uses it.

### Feasible

This filter removes odd structures. All three rules come from polymers that have really been made:

1. Every atom, with its direct neighbours, occurs in a measured polymer.
2. Every ring system occurs in a measured polymer.
3. The [synthetic accessibility score](https://doi.org/10.1186/1758-2946-1-8) is no worse than that of 95% of measured polymers (4.13 on a scale from 1, easy, to 10, hard).

| | Pass all three | Fail rule 1 | Fail rule 2 | Fail rule 3 |
|---|---|---|---|---|
| Measured polymers, each checked against the others | 91% | 4% | 1% | 5% |
| PI1M, 2,000 polymers | 62% | 37% | 2% | 2% |

Passing does not prove that a polymer can be made. A plausible route from known monomers will be checked by hand for the final leads.

## Settings

The learning settings were picked with a short trial: 2,000 strings per option, scored by the steering model only. The option whose chosen polymers had the best typical cautious Tg won.

| Method | Option | Typical cautious Tg |
|---|---|---|
| `conditioning_loop` | **4 passes, rate 0.0001** | **129 °C** |
| | 8 passes, rate 0.0002 | 113 °C |
| | 4 passes, rate 0.0005 | 97 °C |
| `genetic` | **20% of children also edited** | **97 °C** |
| | 50% | 91 °C |
| | 90% | 91 °C |

`loop` uses the same settings as `conditioning_loop`. These numbers only choose settings. They are not results.

## How the methods will be compared

The judge model is never used during a search. It runs once, on the finished searches.

- **Hit:** meets the hydrogen and Tg goals according to the judge model, and is not already measured.
- **Dependable hit:** a hit that is also feasible and has a similarity of at least 0.3 to a polymer the judge learned from.

**Main result:** dependable hits as a share of all 20,000 strings. Unusable and repeated strings stay in the total.

**Three-goal trade-off:** hydrogen, Tg and aromatic content together. Two numbers are reported for the dependable hits that meet all three goals:

- how many are not beaten by any measured polymer, meaning none is at least as good on all three,
- how much they add to the volume covered by the best measured trade-offs (the hypervolume).

This compares predicted Tg values with measured ones, and the measured polymers are only those in this project's dataset.

**Also reported:** hits missing from PI1M, hits in the order they were written, and every seed separately.

**Reference:** plain screening, which takes the 20,000 best labelled PI1M polymers by cautious Tg and scores them the same way.

## Running it

```bash
uv run python -m polyshield.feasible                               # build the feasibility filter
uv run python -m polyshield.loop_trial conditioning_loop           # settings trial, also for genetic
uv run python -m polyshield.loop mac_version conditioning_loop 0   # one method, one seed
uv run python -m polyshield.compare_search                         # once, after every search is done
```

Each round is saved, so a search can be stopped and resumed.
