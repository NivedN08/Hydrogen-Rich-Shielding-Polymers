# Predicting the glass transition temperature

This page describes the version 2 Tg models: what they were trained on, how accurate they are and where they should not be trusted.

The numbers come from `src/polyshield/compare_tg.py` and `src/polyshield/build_tg.py`, which write [`results/tg_comparison.json`](results/tg_comparison.json), [`results/tg_error_bars.json`](results/tg_error_bars.json) and [`results/tg_steering_and_judge.json`](results/tg_steering_and_judge.json).

## Data

7,161 polymers with measured Tg values from PolyInfo and Bicerano. No predicted values are used. Every feature describes the real chain, so a polymer gets the same prediction wherever its repeat unit is cut.

## Accuracy

Average error in °C, from three tests of increasing difficulty:

| Model | Random polymers held back | New ring systems | New polymer families |
|---|---|---|---|
| Random forest, 17 descriptors (version 1's model type) | 33.1 | 51.3 | 44.8 |
| Gradient-boosted trees | 23.4 | 34.2 | 39.8 |
| Gaussian process | **20.9** | **31.3** | **38.0** |

- **Random:** five folds, repeated with three seeds. R² for the Gaussian process is 0.91.
- **New ring systems:** polymers with the same set of rings are held back together. R² is 0.85.
- **New families:** every polymer with a given PolyInfo family label is held back at once, for 22 families in turn. R² is 0.78. Always guessing the average would give an error of 101.0 °C.

The third column is the fairest guide for new chemistry. Errors by family run from 22.5 °C (polyketones) to 77.6 °C (polysulfones).

The settings were not tuned for accuracy. Boosting was made coarser once, for speed, after its first split.

## The target region is harder

The goal is at least 8% hydrogen by mass and a Tg of at least 200 °C. Only 32 measured polymers meet it. Of the 24 with no doubt over their values, 9 are addition polynorbornenes, the largest group.

| Gaussian process | Predicted to pass | Correct | Out of |
|---|---|---|---|
| Random polymers held back (average of three seeds) | 29.0 | 17.3 | 32 |
| New ring systems (average of three seeds) | 10.0 | 6.7 | 32 |
| New polymer families | 6 | 1 | 32 |

For unfamiliar chemistry, a predicted pass is therefore weak evidence. Two effects follow from this:

- **Good polymers get missed.** The polymers that pass are predicted 41 °C too low on average, even in the random test. Part of this is expected when only the highest measured values are examined.
- **High predictions run too high.** A generator searches for the highest predictions, so it will tend to find polymers the model overestimates. A second model is used to check for this (see below).

Generated polymers will be reported with error bars, and no lead will be chosen on a predicted value alone.

## Error bars

The Gaussian process gives a range with each prediction. A 90% range should contain the measured value 90% of the time.

| Test | 90% range contains the measured value |
|---|---|
| Random polymers held back | 92% |
| New ring systems | 90% |
| New polymer families | 84% |
| New polymer families, ranges widened by 1.23 | 90% |

The widening factor was checked on families that were not used to set it. Version 2 uses the widened ranges for generated polymers.

## Doubtful values

60 polymers have a long alkyl chain and a high reported Tg, which may be a melting point. Leaving them out of training changes the random-test error by less than 0.1 °C. Eight of them meet the goal, so those eight were checked against published papers:

- **One is probably a real Tg.** It is a rigid polyimide, its value fits its close relatives, and [the group that makes polyimides from the same diamine](https://doi.org/10.5772/26601) measures Tg with standard methods. The exact value was not found in a paper.
- **Seven could not be confirmed.** They belong to one series of polyamides whose source paper was not found, and three of them don't fit the trend of the rest.

All 60 therefore stay out of the two models below.

Three other high-hydrogen values had already been removed as probable melting points, and the check supports that. Two are above the polymer's melting point, which is impossible for a Tg: one polymer [melts at about 110 °C](https://patents.google.com/patent/US4833183A/en), and the other lies between two nylons that melt at 164 and 167 °C (*Review of Physical Chemistry of Japan* 37, 1967, p. 108). The third is far above its closest relative, nylon 4,2, which has a [published Tg of about 120 °C](https://doi.org/10.1002/pol.1984.170220618). A longer, more flexible chain should lower Tg, not raise it. No published value was found for the polymer itself.

## Steering and judge models

If one model both guided the generator and scored its results, the generator could win by exploiting that model's mistakes. So the data is split in two, and no polymer in one half is a close relative (similarity of 0.7 or more) of any polymer in the other.

| Model | Type | Trained on | Average error on the other half |
|---|---|---|---|
| Steering, guides the generator | Gaussian process | 3,551 polymers | 27.1 °C |
| Judge, scores the results | Gradient-boosted trees | 3,550 polymers | 29.0 °C |

Each half has 12 polymers that meet the goal. The judge's type was chosen by a rule set before its results were seen: use a different type from the steering model if its error is within 10% of the Gaussian process. It was 7% higher.

**The judge is not fully independent.** On polymers that neither model has seen, their errors have a correlation of 0.73. The judge will catch some of the steering model's mistakes but not all of them, so agreement between the two is not proof. The strongest leads will still need simulation or a lab measurement.
