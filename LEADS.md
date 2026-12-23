# The leads

This page lists the leads and says how they were chosen from everything the [searches](LOOP.md) found. There was no fixed number: every checked polymer that passed became a lead.

> **Status:** seven leads. Every Tg given for them is a prediction. None has been made or simulated yet.

## The seven leads

![The repeat units of the seven leads](figures/leads.svg)

| Lead | Hydrogen | Predicted Tg (90% range) | Chance of 200 °C or more | Judge's Tg | Aromatic atoms | Found by |
|---|---|---|---|---|---|---|
| L1 | 8.0% | 291 °C (201–380) | 95% | 353 °C | 72% | Generator, `loop` |
| L2 | 8.0% | 282 °C (198–367) | 95% | 214 °C | 67% | `genetic` |
| L3 | 8.0% | 286 °C (197–375) | 94% | 338 °C | 72% | Generator, `conditioning_loop` |
| L4 | 8.0% | 281 °C (194–367) | 94% | 368 °C | 72% | Generator, `conditioning_loop` |
| L5 | 8.2% | 277 °C (190–365) | 93% | 234 °C | 48% | `genetic` |
| L6 | 8.0% | 276 °C (190–362) | 93% | 256 °C | 67% | Generator, `conditioning_loop` |
| L7 | 8.1% | 273 °C (189–357) | 92% | 201 °C | 67% | `genetic` |

They are in order of chance, but the differences are far too small to say that one is better than another. None is in PI1M or the measured data. That does not prove nobody has ever made them.

**L6 has the best support.** A measured polymer with the same backbone, without the extra methyl-bearing ring, already passes 200 °C, and both monomers start from known compounds. That polymer has just under 8% hydrogen. L2 is related to it too.

### How each could be made

| Lead | Route |
|---|---|
| L1 | [Suzuki coupling](https://doi.org/10.1002/marc.200900063) of two dibromides, one first turned into its boronic ester. One takes 4 steps from 2-bromo-6-nitrotoluene, the other is 1,4-dibromo-2,3-dimethylbenzene. The most crowded lead, so chains may stay short |
| L2 | [Nickel coupling](https://doi.org/10.1021/ma00032a031) of a bisphenol triflate. The bisphenol takes 2 steps from 2-cyclopentenone, 4-tert-butylphenylboronic acid ([known type of addition](https://doi.org/10.1021/ja980666h)) and phenol |
| L3 | Suzuki coupling of 1,3-dibromo-5-(4-tert-butylphenyl)benzene and 1,4-dibromo-2,3,5-trimethylbenzene, one first turned into its boronic ester |
| L4 | Suzuki coupling of 2,5-dibromo-4'-tert-butylbiphenyl and 1,5-dibromo-2,3,4-trimethylbenzene, one first turned into its boronic ester |
| L5 | [Direct amide formation](https://doi.org/10.1002/pol.1975.170130609) from one amino acid monomer, which takes 5 steps from 2-cyclopentenone, 1,4-dibromobenzene and o-toluidine |
| L6 | Suzuki coupling of the triflate of bisphenol Z, an industrial compound, and the boronic ester of 1,5-dibromo-2,3,4-trimethylbenzene |
| L7 | Suzuki coupling with 1,4-benzenediboronic acid. The other monomer takes 4 steps from 5,5-dimethyl-2-cyclohexenone, with a hinge like that of [bisphenol TMC](https://doi.org/10.1002/marc.1991.030120205) |

These are proposed routes based on known types of reaction. They have not been tried or reviewed by a synthetic chemist. In all but L5 and L6, some units can join either way round, so the chain would be less regular than the drawing.

Related polymers are real: polyphenylenes like L3 and L4 have been made by Suzuki coupling, and one is [tough with a high Tg](https://doi.org/10.1002/anie.200700966). Others of that kind have a [Tg between 125 and 240 °C](https://doi.org/10.1002/macp.201600561), lower than predicted here, so L3 and L4 could turn out lower too.

### Compared with known materials

| Material | Hydrogen | Tg | Aromatic atoms | Gamma shielding per gram at 662 keV, against polyethylene |
|---|---|---|---|---|
| Polyethylene | 14.4% | -78 °C | 0% | 100% |
| Addition polynorbornene | 10.7% | about [350](https://patents.google.com/patent/US6350832B1/en)–[370 °C](https://patents.google.com/patent/US5468819A/en) | 0% | 97% |
| **The seven leads** | **8.0–8.2%** | **273–291 °C, predicted** | **48–72%** | **95%** |
| PEEK | 4.2% | 146 °C | 82% | 91% |
| Kapton | 2.6% | 399 °C | 83% | 90% |

Tg values for polyethylene, PEEK and Kapton are from Bicerano's dataset. Gamma shielding is calculated from the formula with NIST values.

- **Against PEEK:** about twice the hydrogen, and a higher Tg if the predictions hold.
- **Against Kapton:** about three times the hydrogen, but a lower Tg.
- **Against polyethylene:** just over half the hydrogen, but they should stay rigid well above the temperature where polyethylene melts, if the predictions hold.
- **Addition polynorbornene beats every lead on both hydrogen and Tg.** What the leads add is aromatic content, a rough proxy for radiation tolerance. If that turns out not to matter, polynorbornene is the better choice.

### From all candidates to seven

| Step | Polymers left |
|---|---|
| Dependable hits from all searches | 8,945 |
| Both models agree, familiar to both | 7,770 |
| At least an 80% chance | 1,790 |
| Not in PI1M | 1,790 |
| One per group | 515 |
| Checked by hand | 40 |
| **Can plausibly be made** | **7** |

- **25 of the 40 failed on crowding** and 8 on another question. Every verdict and reason is in [`results/lead_checks.csv`](results/lead_checks.csv).
- **475 groups passed the bar but were not checked by hand**, so there are probably more leads among them.
- **No polymer from plain screening or random picks passed the bar.**

## How they were chosen

The rule was written after the search results were known. About 40 example structures had been seen while checking those results, but none had been ranked. The bar in step 3 was set using measured polymers only. The rule was saved before any candidate was ranked with it.

### The rule

Start with every dependable hit from all 18 searches and from plain screening, whichever method found it. Then keep only those that pass each step:

1. **Not already measured.**
2. **Both models agree.** The steering model and the judge each predict a Tg of at least 200 °C, and each learned from a polymer with a similarity of at least 0.3.
3. **At least an 80% chance of a real Tg of 200 °C or more**, estimated by a third model trained on all 7,101 measured polymers.
4. **New:** not in PI1M.
5. **One per group.** Of polymers with a similarity of 0.6 or more, only the one with the best chance stays.
6. **Can plausibly be made**, checked by hand as described below. At most 40 are checked, best chance first.

### Why 80%

Measured polymers were held back from the model, which then estimated their chances. These are the ones given at least 80%, among polymers about as unfamiliar as the generated ones (similarity of 0.3 to 0.6):

| Held back | Given at least 80% | Really 200 °C or more |
|---|---|---|
| Random polymers | 132 | 119 (90%) |
| New ring systems | 769 | 737 (96%) |
| New polymer families | 1,051 | 997 (95%) |

Two limits:

- Few of these are hydrogen-rich. Of those with at least 8% hydrogen, the three tests gave 6, 1 and 1 polymers a chance of 80% or more. All of them passed, but that is a very small sample.
- The searches looked for high predictions, so they favour polymers the models overestimate. The real success rate for leads will probably be lower than in the table.

### The check by hand

A polymer passes only if all four answers are yes:

1. **Link:** is there a known reaction that forms the bonds joining its repeat units?
2. **Monomers:** are the monomers known, or a few ordinary steps from known compounds?
3. **Clean:** is it free of groups that would interfere with that reaction or react in use, such as a free amine or phenol?
4. **Room:** does it avoid bonds between rings that are blocked on both sides, which are hard to form in long chains?

This is a judgement from published chemistry, not proof that the polymer can be made.

Three details were settled while checking:

- **Room is measured by code**, to avoid misreading a drawing. A bond between two rings, or an oxygen joining them, has four places beside it. It fails if more than two are taken. A ring's bond to a hinge carbon has two places, and fails if both are taken. A tert-butyl group takes two places.
- **"A few steps" means at most five** for each monomer, from compounds listed in PubChem.
- **A doubtful answer counts as no.**

### Checking the rest

The first seven leads came from the best 40. The limit of 40 was then lifted, after those leads were known, to see how many more there are. The other 475 groups get the same four questions. Room is checked first by code, and 123 of them have it. Three things are stricter or clearer this time, and the first two also apply to the first 40:

- **Room must hold whichever way round the units can join**, not only as drawn.
- **Proposed monomers are joined by a program**, which confirms that they give the intended polymer.
- **All steps count towards the limit of five**, including those that prepare a second piece of the same monomer.

An earlier answer changes only if new evidence shows that the reason given for it was wrong. Any change is listed.

## Running it

```bash
uv run python -m polyshield.leads bar         # the table above
uv run python -m polyshield.leads shortlist   # steps 1 to 5
uv run python -m polyshield.leads compare     # the tables and drawing of the leads
```
