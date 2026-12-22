# What was wrong with version 1

Version 1 of this project claimed to design radiation-resistant polymers with a closed-loop generative model. Rechecking its data, code and logs showed that its main results do not hold. This page lists each problem, the evidence and what version 2 does about it.

**Please do not use the version 1 `MAC` or `Tg` columns, or cite its three lead polymers.** This includes `PI1M_Tg_MAC.csv` in the [Zenodo release](https://zenodo.org/records/17033425).

Every number below comes from [`audit/reproduce_v1.py`](audit/reproduce_v1.py), which writes [`audit/results.json`](audit/results.json). The version 1 files are kept unchanged in [`archive_v1/`](archive_v1) and under the git tag `v1`.

## Summary

| Version 1 said | What the files show |
|---|---|
| Mass attenuation (MAC) values came from literature | They were calculated at 1.25 MeV by a script that left out hydrogen |
| MAC ≥ 0.0569 cm²/g marks good shielding | With hydrogen counted, 97.0% of the dataset passes |
| The three leads are strong shields | They rank in the bottom 10% of the dataset at 662 keV and the bottom 5% at 100 keV |
| Tg labels were experimental where available | 849,439 of the 849,653 labels marked "not predicted" are another model's predictions |
| Tg model: R² 0.92, error 10.7 °C | R² 0.920 was scored on training data, with a logged error of 15.7 °C. Cross-validation implies R² of about 0.80 |
| MAC model: R² > 0.99 | No supporting run. The only training log ends in a crash |
| More than 98% of generated strings were valid | 70 of 200 (35%) in the training log |
| More than 95% were unique | 3,009 of 20,000 (15%) |
| Hit rate rose to 40–50% as the generator adapted | The same 9 molecules were rescored, and the predictions were swapped |
| 3.7× hit rate, +42% novelty, 41% diversity loss | No code or log contains these results |

## Shielding values

**The cause was missing hydrogen.** `1Dataset/data_mac.py` counted atoms with RDKit's `GetAtoms()`, which skips hydrogens that are not written out. Each label became an average of carbon, nitrogen and oxygen values, and at 1.25 MeV those are almost the same. Repeating the calculation without hydrogen matches all 919,357 readable rows to rounding error.

- As stored, the middle half of the values spans 0.025%. With hydrogen it spans 3.3%.
- As stored, 4.3% of rows reach the 0.0569 cutoff. With hydrogen, 97.0% do, so the cutoff selects nothing.
- With hydrogen, MAC at 1.25 MeV mostly tracks hydrogen content (correlation 0.97). Only 0.13% of rows match or beat polyethylene.

**Two elemental values were also wrong.** The other 24 of 26 match NIST exactly, but phosphorus was entered as 0.05150 (NIST: 0.05515) and tellurium as 0.04822 (NIST: 0.04882). This affected 34,273 rows.

**The leads shield poorly.** Using a separate library (xraylib), with the share of the dataset that scores lower:

| | 100 keV | 662 keV |
|---|---|---|
| Lead 1 | 2.9% | 8.0% |
| Lead 2 | 2.3% | 6.4% |
| Lead 3 | 4.2% | 9.7% |

Polyethylene beats all three at both energies.

Another 4,881 rows were left out of these figures because they contain impossible bonding that current RDKit versions reject.

## Glass transition temperatures

- **Predictions were treated as measurements.** Of 849,653 labels marked "not predicted", 849,439 equal the `Tg_pred` column of `PI1M_MF_1.csv`.
- **Some units were wrong.** Of the other 214, 187 match PolyInfo values in °C, and 22 are Bicerano values in kelvin stored as °C. Polyethylene is listed at 195 °C; the source says 195 K, which is −78 °C.
- **The test data was in the training data.** The final model was fitted on every row, then "tested" on 20% of the same rows.
- **PolyInfo was used but not cited.**

## Generator

- The sampling script discarded invalid strings and drew again until it had enough, so its output was always 100% valid.
- One string appears 1,935 times in 20,000.
- Four of 3,009 unique molecules met both cutoffs (0.13%). In the existing PI1M dataset, 1,288 of 924,238 did (0.14%). The generator did no better than picking at random.

## The closed loop

- **The generator never changed.** The random seed was fixed, and all 7 output folders contain the same strings in the same order.
- **The 15 "rounds" rescored the same 9 molecules**, between 2 and 9 at a time. The final hit rates are 1 of 2 and 3 of 8.
- **The jump is a change of predictions.** In the first 10 runs the predicted Tg was about 119–135 °C. In the last 5 it was 208–253 °C for the same molecules. Those last values are identical to the ones from the original sampling run.
- **The loop's descriptor file was mislabelled.** The retraining step was pointed at a file that held a different set of 17 descriptors under the original names. 14 of the 17 do not match, for example an exact molecular weight of 9.0 instead of 123.04. The original sampling run was not affected.
- **The retraining labels were not measurements.** All 7 rows in the retraining pool are copies or averages of model predictions, and the model's own score was one of its inputs.

## Methods described but not found

No code was found for scaffold-aware splits, quantile regression forests, randomized SMILES augmentation, early stopping, the novelty term or the ablation runs. The counts of 8,752 valid, 8,123 unique and 426 clusters also appear in no code or log. They may have existed outside the saved files, but they cannot be checked, so version 2 does not use them.

## What version 2 changes

1. Shielding is calculated from the chemical formula, including hydrogen. No model is involved.
2. The Tg model is trained on measured values only, and tested on polymer families it has not seen.
3. The goal is heat-resistant, hydrogen-rich polymers. Version 2 makes no claim of radiation resistance.
4. The generator is compared with random picks, simpler versions of itself, a genetic algorithm and direct screening of PI1M.
5. Hit rates count every string sampled, including invalid ones and repeats, in run order and over several seeds.
