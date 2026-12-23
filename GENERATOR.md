# Writing new polymers

This page describes the version 2 generator: what it is, what it learns from and how its output is counted.

> **Status:** all three planned training runs are done, and they agree closely. The [improvement loop](LOOP.md) has not been run, and the judge model has not scored any generated polymer yet.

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

## Results (three seeds)

The same generator was trained three times from different random starting points (seeds 0, 1 and 2), each time on the same 295,759 polymers. For each request, each run wrote 1,000 strings. The table gives the average of the three runs, with the lowest and highest in brackets. The numbers come from [`results/generator_mac_version.json`](results/generator_mac_version.json), and each run has its own file next to it.

| Asked for | Usable | Usable, unique and new | Typical hydrogen | Typical predicted Tg |
|---|---|---|---|---|
| Nothing | 96.0% (95.2–96.5) | 82.6% (81.1–83.9) | 7.1% (6.9–7.2) | 52 °C (50–57) |
| 7% hydrogen, 70 °C | 95.0% (94.2–96.3) | 86.4% (86.2–86.5) | 7.0% (7.0–7.0) | 67 °C (65–70) |
| 10% hydrogen, 0 °C | 97.2% (96.6–98.1) | 87.7% (86.3–90.1) | 10.0% (10.0–10.0) | 1 °C (0–3) |
| 5% hydrogen, 230 °C | 90.3% (88.1–93.4) | 78.5% (77.1–79.8) | 5.0% (4.9–5.0) | 216 °C (212–218) |
| **The goal: 9% hydrogen, 230 °C** | **82.3% (80.5–84.2)** | **68.4% (66.8–69.3)** | **8.9% (8.8–8.9)** | **182 °C (178–185)** |

"Typical" is the median of the usable polymers in a run. The generator follows both requests closely, except that Tg falls short when high hydrogen and high Tg are asked for together, which is the hard combination.

The ranges show how much training and sampling luck matter. They don't cover the choice of training polymers, which was the same in all three runs.

### Meeting the goal, according to the steering model

The goal is at least 8% hydrogen and a Tg of at least 200 °C. When asked for it, an average of 239 of 1,000 strings (223–253) are different polymers that the steering model says meet it. With no request, none did in any run. For comparison, 129 of the 300,759 labelled PI1M polymers do.

**This does not mean that hundreds of good polymers were found.** It shows the generator can do what the steering model rewards, and here that model is unreliable:

- **These polymers are unfamiliar.** Over the three runs, 683 of the 717 have a similarity below 0.3 to every measured polymer the steering model learned from.
- **High predictions for unfamiliar polymers are often wrong.** In the tests on measured polymers, only 3 of 13 unfamiliar ones predicted to meet the goal really did, against 21 of 30 familiar ones. These counts are small, and one polymer can appear in more than one of the three tests.
- **The error bars are wide.** The typical 90% range is 225 °C from end to end. None of the 717 has its whole range above 200 °C.

They are varied, though: in an average run they fall into 230 groups of similar structures, and 216 of them are new.

## Running it

```bash
uv run python -m polyshield.label_pi1m 33                 # label about 300,000 polymers
uv run python -m polyshield.train_generator mac_version 0  # train one seed
uv run python -m polyshield.evaluate_generator mac_version 0
uv run python -m polyshield.evaluate_generator mac_version summary   # after seeds 0, 1 and 2
```

Labelling and training save their progress and can be stopped and resumed.
