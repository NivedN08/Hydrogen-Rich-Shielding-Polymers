# Searching for polymers that meet the goal

This page describes how version 2 searches for hydrogen-rich, heat-resistant polymers, how the methods were compared, and what was found. The rules were fixed before any full search was run, and were not changed afterwards.

> **Status:** all 18 searches (six methods, three seeds each) are finished and scored. The [leads](LEADS.md) have been chosen from them. Every Tg on this page is a prediction, not a measurement.

## The question

Does a generator that learns from its own best polymers find more polymers that meet the goal than simpler methods do? The goal is at least 8% hydrogen and a Tg of at least 200 °C. A third goal, at least 20% aromatic atoms, is a rough proxy for radiation tolerance. It is not a damage measurement.

## Results

**The generator that is given a request and also learns found the most.** Its worst seed found more than the best seed of any other method. **But much of that lead is in polymers that would be hard to make.** Counting only those with [room for their bonds to form](LEADS.md#the-check-by-hand), it finds about 1.2 times as many as the genetic method instead of 2.2, though still 1.9 times as many different groups.

| Method | Dependable hits in 20,000 strings | Groups of similar structures | Not in PI1M | Not beaten by a measured polymer |
|---|---|---|---|---|
| `conditioning_loop` | **1,737** (1,277–2,307) | **539** (412–660) | 1,728 | 1,570 |
| `genetic` | 797 (559–1,034) | 165 (145–192) | 793 | 756 |
| `loop` | 722 (493–945) | 269 (209–314) | 716 | 635 |
| `conditioning` | 114 (97–127) | 88 (76–97) | 105 | 86 |
| `generator_plain` | 0.3 (0–1) | 0.3 (0–1) | 0.3 | 0.3 |
| `random_pi1m` | 0.3 (0–1) | 0.3 (0–1) | 0 | 0.3 |
| Plain screening of PI1M | 11 | – | 0 | 8 |

Numbers are averages over three seeds, with the lowest and highest seed in brackets. "Dependable" and "not beaten" are defined in [How the methods were compared](#how-the-methods-were-compared). The groups column was added after the results were known, so that near-copies are not mistaken for variety.

As a share of all strings written, that is 8.7% for `conditioning_loop`, 4.0% for `genetic`, 3.6% for `loop` and 0.6% for `conditioning`.

**Screening could not catch up with a bigger budget.** Scoring all 301,229 labelled PI1M polymers, instead of the best 20,000, raises the judge's hits only from 110 to 113. About two thirds of PI1M has not been labelled.

**Both the request and the learning matter.** The request gives a head start, and learning does most of the work after that:

| Average dependable hits after | Round 1 | Round 5 | Round 10 |
|---|---|---|---|
| `conditioning_loop` | 16 | 584 | 1,737 |
| `genetic` | 16 | 252 | 797 |
| `loop` | 0 | 11 | 722 |
| `conditioning` | 16 | 69 | 114 |

The three methods that learn were still finding more at round 10, so the totals depend on the budget. By the last round `loop` was finding dependable hits as often as `conditioning_loop` (13% and 12% of strings), so its gap could narrow in a longer search.

**On the three-goal trade-off**, dependable hits from `conditioning_loop` add 299% to the volume covered by measured polymers, against 286% for `loop`, 258% for `genetic`, 219% for `conditioning` and 77% for plain screening.

### Does the lead hold up?

These checks were added after the results were known. They test the main result and do not replace it.

| Stricter rule | `conditioning_loop` | `genetic` | `loop` |
|---|---|---|---|
| Tg of at least 250 °C | **531** (272–795) | 235 (98–399) | 157 (121–183) |
| Similarity of at least 0.40 | **64** (58–69) | 21 (17–27) | 41 (29–63) |
| Hydrogen of at least 9% | 25 (10–53) | 24 (14–36) | **38** (19–49) |
| Room for the bonds to form | **368** (302–403) | 306 (280–326) | 179 (170–193) |
| Groups of similar structures, with room | **169** (160–176) | 90 (78–105) | 90 (80–98) |
| Share of the different polymers written | **13.1%** (9.7–17.2) | 8.7% (6.3–11.3) | 4.3% (3.1–5.5) |

- It leads on average in five of the six, but **not when more hydrogen is required**. There, the methods are about equal.
- **Only 21% of its hits have room for their bonds to form**, against 38% for the genetic method. The feasibility filter does not look at crowding, so the generator learned to pack bulky groups together, which raises the predicted Tg. With this rule the two methods' ranges overlap. The generator's advantage is then mainly variety.
- Over half of the strings from the genetic method repeated earlier ones, and repeats count against it. Counting each polymer once, `conditioning_loop` still leads on average, but the seeds overlap.

### What these results do not show

- **None of these polymers is known to reach 200 °C.** When the judge was tested on measured polymers it had not seen, it said 5 meet the goal and 3 of them did. It also shares some errors with the steering model (correlation 0.73), so the two agreeing is weaker evidence than it sounds.
- **Most hits are close to the limits.** The typical one from `conditioning_loop` has 8.2% hydrogen and a predicted Tg of 229 °C, and a similarity of 0.33 to a polymer the judge learned from, where 0.3 is the cutoff.
- **Only 2 of the 5,212 hits from `conditioning_loop` have a cautious Tg of 200 °C or more.**
- **The three-goal gain depends on the aromatic goal.** Only 10 measured polymers meet all three goals, so they are easy to add to. On hydrogen and Tg alone, about 7 of the 1,737 dependable hits are not beaten by a measured polymer. Measured polynorbornenes already reach 350 °C with 11% hydrogen.
- **Feasible means it passed a filter**, not that a route to make it has been found.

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

Passing does not prove that a polymer can be made. For the final [leads](LEADS.md), a [route from known compounds](ROUTES.md) was checked by hand.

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

## How the methods were compared

The judge model was never used during a search. It ran once, on the finished searches.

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
uv run python -m polyshield.search_checks                          # the stricter checks
```

Each round is saved, so a search can be stopped and resumed.
