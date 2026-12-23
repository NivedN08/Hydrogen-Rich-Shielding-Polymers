# Writing new polymers

This page describes the version 2 generator: what it is, what it learns from and how its output is counted.

> **Status:** one of three planned training runs is done. The results below are from that run (seed 0) and will be updated with averages and ranges. The judge model has not scored any generated polymer yet.

## The model

A small GPT with 4.9 million parameters. It writes a polymer's repeat unit one symbol at a time, where each atom is one symbol. Its settings are in the `generator` section of `config.yaml`.

It can be asked for two things: a hydrogen content and a Tg. During training these two labels are hidden for 15% of the polymers. The same trained model can therefore write with or without a request, which makes that comparison fair.

## Training data

PI1M, a public set of about one million machine-generated polymers, shuffled once with a fixed seed. Each usable polymer gets:

- **Hydrogen content,** calculated exactly from its formula.
- **Tg,** predicted by the [steering model](TG_MODEL.md). These are predictions, not measurements.

The judge model's predictions are saved in a separate folder that the training code never reads. Each polymer appears once, either in training or in validation, however its repeat unit is written.

## What counts as usable

A string is usable if it is readable, is a linear repeat unit with two matching ends, has no net charge, unpaired electrons or isotope labels, and contains only elements in the NIST table. This rule is defined once, in `src/polyshield/candidates.py`, and is used for both PI1M and generated polymers.

## How results are counted

- Strings are sampled once. Nothing is redrawn or removed.
- Unusable and repeated strings stay in the total.
- "New" means not anywhere in PI1M, including the part not used for training, and not in the measured data. The comparison doesn't depend on how the repeat unit is written.
- Tg shown while testing the generator comes from the steering model. It shows whether requests are followed, not whether a polymer is good. Final results are scored by the judge model.

## Results so far (one seed)

Trained on 295,759 polymers. For each request, 1,000 strings were written. The numbers come from [`results/generator_mac_version_seed0.json`](results/generator_mac_version_seed0.json).

| Asked for | Usable | Usable, unique and new | Typical hydrogen | Typical predicted Tg |
|---|---|---|---|---|
| Nothing | 95.2% | 81.1% | 6.9% | 57 °C |
| 7% hydrogen, 70 °C | 94.5% | 86.2% | 7.0% | 70 °C |
| 10% hydrogen, 0 °C | 96.6% | 86.3% | 10.0% | 1 °C |
| 5% hydrogen, 230 °C | 89.5% | 77.1% | 5.0% | 218 °C |
| **The goal: 9% hydrogen, 230 °C** | **82.3%** | **69.3%** | **8.9%** | **185 °C** |

"Typical" is the median of the usable polymers. The generator follows both requests closely, except that Tg falls short when high hydrogen and high Tg are asked for together, which is the hard combination.

### Meeting the goal, according to the steering model

The goal is at least 8% hydrogen and a Tg of at least 200 °C. When asked for it, 253 of 1,000 strings are different polymers that the steering model says meet it. With no request, none did. For comparison, 129 of the 300,759 labelled PI1M polymers do.

**This does not mean 253 good polymers were found.** It shows the generator can do what the steering model rewards, and here that model is unreliable:

- **These polymers are unfamiliar.** 239 of the 253 have a similarity below 0.3 to every measured polymer the steering model learned from.
- **High predictions for unfamiliar polymers are often wrong.** In the tests on measured polymers, only 3 of 13 unfamiliar ones predicted to meet the goal really did, against 21 of 30 familiar ones. These counts are small, and one polymer can appear in more than one of the three tests.
- **The error bars are wide.** The typical 90% range is 227 °C from end to end. None of the 253 has its whole range above 200 °C.

They are varied, though: they fall into 243 groups of similar structures, and 228 of them are new.

## Running it

```bash
uv run python -m polyshield.label_pi1m 33                 # label about 300,000 polymers
uv run python -m polyshield.train_generator mac_version 0  # train one seed
uv run python -m polyshield.evaluate_generator mac_version 0
```

Labelling and training save their progress and can be stopped and resumed.
