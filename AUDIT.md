# Version 1 review: corrections and improvements

A full recheck of version 1 found errors in its shielding values, temperature labels and evaluation. This page explains each one and how version 2 fixes it. The corrections change the main results, so version 2 rebuilds the project from corrected data.

**Please do not use the version 1 `MAC` or `Tg` columns, or cite its three lead polymers.** This includes `PI1M_Tg_MAC.csv` in the [Zenodo release](https://zenodo.org/records/17033425).

The numbers below come from [`audit/reproduce_v1.py`](audit/reproduce_v1.py), which writes [`audit/results.json`](audit/results.json). The original files are in [`archive_v1/`](archive_v1) and under the git tag `v1`.

## Summary

| Topic | Version 1 | Correction |
|---|---|---|
| Source of shielding (MAC) values | Literature | Calculated at 1.25 MeV, without counting hydrogen |
| MAC cutoff of 0.0569 cm²/g | Marks good shielding | Too low to be useful: with hydrogen counted, 97.0% of the dataset passes |
| Shielding of the three leads | Strong | Bottom 10% of the dataset at 662 keV and bottom 5% at 100 keV |
| Tg labels | Experimental where available | 849,439 of the 849,653 labels marked "not predicted" are another model's predictions |
| Tg model | R² 0.92, error 10.7 °C | R² 0.920 included training data, with a logged error of 15.7 °C. Cross-validation implies R² of about 0.80 |
| MAC model | R² > 0.99 | Withdrawn. MAC follows directly from the chemical formula, so no model is needed |
| Valid generated strings | More than 98% | 70 of 200 (35%) before invalid strings are filtered out |
| Unique generated strings | More than 95% | 3,009 of 20,000 (15%) |
| Hit rate over the loop | Rose to 40–50% | The rise came from a change in the input predictions, not from the generator |
| 3.7× hit rate, +42% novelty, 41% diversity loss | Headline results | Withdrawn. Version 2 will report its own measurements |

## Shielding values

**Hydrogen was left out.** `1Dataset/data_mac.py` counted atoms with RDKit's `GetAtoms()`, which skips hydrogens that are not written out. Each label became an average of carbon, nitrogen and oxygen values, and at 1.25 MeV those are almost the same. Repeating the calculation without hydrogen matches all 919,357 readable rows to rounding error, which confirms the cause.

- As stored, the middle half of the values spans 0.025%. With hydrogen it spans 3.3%.
- As stored, 4.3% of rows reach the 0.0569 cutoff. With hydrogen, 97.0% do, so a different goal is needed.
- With hydrogen, MAC at 1.25 MeV mostly tracks hydrogen content (correlation 0.97). Only 0.13% of rows match or beat polyethylene.

**Two elemental values needed correcting.** The other 24 of 26 match NIST exactly. Phosphorus was entered as 0.05150 (NIST: 0.05515) and tellurium as 0.04822 (NIST: 0.04882). This affected 34,273 rows.

**The leads rank low once hydrogen is counted.** These figures use a separate library (xraylib) and show the share of the dataset that scores lower:

| | 100 keV | 662 keV |
|---|---|---|
| Lead 1 | 2.9% | 8.0% |
| Lead 2 | 2.3% | 6.4% |
| Lead 3 | 4.2% | 9.7% |

Polyethylene beats all three at both energies.

Another 4,881 rows were left out of these figures because they contain impossible bonding that current RDKit versions reject.

## Glass transition temperatures

- **Predicted and measured labels were mixed.** Of 849,653 labels marked "not predicted", 849,439 equal the `Tg_pred` column of `PI1M_MF_1.csv`.
- **Some units needed converting.** Of the other 214, 187 match PolyInfo values in °C, and 22 are Bicerano values in kelvin stored as °C. Polyethylene is listed at 195 °C; the source says 195 K, which is −78 °C.
- **The test set overlapped the training set.** The final model was fitted on every row, then tested on 20% of the same rows, which makes the score look better than it is.
- **PolyInfo is one of the data sources** and needs a citation, which the new paper will include.

## Generator

- The sampling script redrew invalid strings until it had enough, so its output was always 100% valid. Version 2 will report validity before any filtering.
- One string appears 1,935 times in 20,000, so version 2 will count repeats against the hit rate.
- Four of 3,009 unique molecules met both cutoffs (0.13%). In the existing PI1M dataset, 1,288 of 924,238 did (0.14%). The generator performed about the same as picking at random, which is why version 2 includes that comparison.

## The closed loop

- **A fixed random seed kept the output the same.** All 7 output folders contain the same strings in the same order, so the generator did not adapt between rounds.
- **The 15 rounds scored the same 9 molecules**, between 2 and 9 at a time. The final hit rates are 1 of 2 and 3 of 8, too few to show a trend.
- **The rise in hit rate follows a change in predictions.** In the first 10 runs the predicted Tg was about 119–135 °C. In the last 5 it was 208–253 °C for the same molecules, matching the predictions from the original sampling run.
- **The loop's descriptor file had mismatched names.** It held a different set of 17 descriptors under the original names, and 14 of the 17 do not match. For example, one exact molecular weight reads 9.0 instead of 123.04. The original sampling run was not affected.
- **Retraining used predicted labels.** All 7 rows in the retraining pool are copies or averages of model predictions, and the model's own score was one of its inputs. New measurements would be needed for true feedback.

## Changes to the methods description

The version 1 paper described a broader method than the released code runs. Its final models are standard random forests tested on a random split. These parts of the description do not apply to it: scaffold-aware splits, quantile regression forests, randomized SMILES augmentation, early stopping, the novelty term and the ablation runs.

The counts of 8,752 valid, 8,123 unique and 426 clusters are withdrawn along with the headline results above. Version 2 only reports results that its own code regenerates.

## What version 2 improves

Items 1 to 3 are done. The others are in progress.

1. Shielding is calculated from the chemical formula, including hydrogen. No model is involved.
2. The Tg model is trained on measured values only, and tested on polymer families it has not seen. See [TG_MODEL.md](TG_MODEL.md).
3. The goal is heat-resistant, hydrogen-rich polymers. Version 2 makes no claim of radiation resistance.
4. The generator will be compared with random picks, simpler versions of itself, a genetic algorithm and direct screening of PI1M.
5. Hit rates will count every string sampled, including invalid ones and repeats, in run order and over several seeds.
