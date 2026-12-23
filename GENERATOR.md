# Writing new polymers

This page describes the version 2 generator: what it is, what it learns from and how its output is counted.

> **Status:** the code works end to end in a small test run. The full training runs, with three seeds, have not been done yet, so there are no quality results to report.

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
- "New" means not in the polymers the generator was trained on.
- Tg shown while testing the generator comes from the steering model. It shows whether requests are followed, not whether a polymer is good. Final results are scored by the judge model.

## Running it

```bash
uv run python -m polyshield.label_pi1m 33                 # label about 300,000 polymers
uv run python -m polyshield.train_generator mac_version 0  # train one seed
uv run python -m polyshield.evaluate_generator mac_version 0
```

Labelling and training save their progress and can be stopped and resumed.
