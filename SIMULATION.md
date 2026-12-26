# Checking Tg by simulation

The Tg values of the [leads](LEADS.md) come from a model trained on measured polymers. Simulating a polymer atom by atom is a separate check that uses no Tg data at all: heat a block, cool it, and see at what temperature it stops shrinking like a liquid.

> **Status:** stage 1, the known polymers, is under way: 5 of 15 runs are finished, one for each polymer. A pass now looks very unlikely, but the rule needs all 15 runs. No lead has been simulated. See [progress so far](#progress-so-far).

## What the speed test showed

**An M2 MacBook Pro can do this.** It simulates about 203 nanoseconds a day for a block of 6,100 atoms (10 chains of polystyrene, 38 units each).

**The forces look right for simple liquids.** These two are built like parts of the leads. Densities are in g/cm³:

| Liquid | Measured | Older version (2.2.1) | Version used (2.3.0) |
|---|---|---|---|
| Ethylbenzene, 25 °C | 0.863 | 0.844 (−2%) | 0.871 (+1%) |
| tert-Butylbenzene, 20 °C | 0.867 | 0.870 (0%) | 0.891 (+3%) |

Version 2.3.0 is used because it was made for the charge model used here, not because it fits these two liquids better.

**The polystyrene block is still too light.** It came out at 1.00 g/cm³ at 25 °C, and the measured value is [1.04–1.065](https://srd.nist.gov/jpcrdreprint/1.555663.pdf). Its density when hot was steady, so the likely cause is cooling: this test cooled it by about 300 °C in 0.35 nanoseconds. Slower cooling closed only a little of the gap: the first stage 1 run cooled about 35 times more slowly and reached 1.01. A density within 2% of the real one [matters for an accurate Tg](https://doi.org/10.1039/D2SM00851C).

## How long the full check would take

One run settles the block, then cools it from 625 to 0 °C in steps of 25 °C, with 1 nanosecond at each of the 26 temperatures. That takes about as long as 27 nanoseconds at the speed above, or about 3.2 hours.

| Stage | Runs | Time on the Mac |
|---|---|---|
| 1. Five known polymers, 3 runs each | 15 | about 48 hours |
| 2. The seven easiest leads, 3 runs each | 21 | about 67 hours |
| 2. The same with 10 runs each | 70 | about 223 hours |

- **Known polymers go first.** Published errors range from [under 10 to about 100 °C](https://doi.org/10.1021/acs.iecr.3c03038), depending on the polymer. If the simulation can't put known polymers in the right order, it says nothing about the leads, and stage 2 should not be run.
- **Three runs give only a rough answer.** One study needed [at least 10 runs](https://doi.org/10.1021/acs.jctc.4c01364) to pin Tg down to within 20 °C, with about 6 nanoseconds at each temperature. That would be better suited to a cluster.

## Stage 1: the known polymers

These were chosen before any run. Each contains only carbon, hydrogen, nitrogen and oxygen, is at least 30% aromatic, and has values in both data sources that agree within 15 °C. They are spaced about evenly from 100 to 400 °C. The values are from Bicerano's *Prediction of Polymer Properties*.

| Polymer | Measured Tg (°C) | Hydrogen (% by mass) |
|---|---|---|
| Polystyrene | 100 | 7.7 |
| Bisphenol Z polycarbonate | 171 | 6.2 |
| Tricyclodecane polycarbonate | 247 | 6.4 |
| A polyquinoxaline | 318 | 3.4 |
| Kapton-type polyimide | 399 | 2.6 |

**The pass mark, also set before any run.** The simulation passes only if both are true:

1. **Order:** the average simulated Tg puts all five in the right order.
2. **Error:** the average error is 38 °C or less after calibration. Simulated Tg usually comes out too high because the cooling is so fast, so a straight line fitted to the other four polymers corrects each one in turn.

The limit of 38 °C is the average error of the [Tg model](TG_MODEL.md) on polymer families it has not seen. A simulation less accurate than that would add nothing.

A run that shows no glass transition at all also counts as a fail.

If it passes, the same line will be used to correct the leads. If it fails, the result will be reported here and stage 2 will not be run.

**One limit to keep in mind:** the leads contain 8.0 to 8.6% hydrogen, which is more than any of these five. The public table has no polymer with that much hydrogen and a Tg above 170 °C.

### Progress so far

Every polymer has finished its first run, with no crashes. At this pace, the other 10 runs need about 33 more hours.

| Polymer | Measured Tg (°C) | Simulated Tg, each run (°C) | Average difference (°C) |
|---|---|---|---|
| Polystyrene | 100 | 256 | +156 |
| Bisphenol Z polycarbonate | 171 | 260 | +89 |
| Tricyclodecane polycarbonate | 247 | 437 | +190 |
| A polyquinoxaline | 318 | 341 | +23 |
| Kapton-type polyimide | 399 | 497 | +98 |

These are early readings, before calibration. The rule, the settings and the choice of polymers have not changed since the first run.

**So far, both parts of the pass mark are missed.**

- **Order:** tricyclodecane polycarbonate came out 96 °C above the polyquinoxaline. It should be 71 °C below.
- **Error:** the average error after calibration is 80 °C, and the limit is 38 °C. Readings that are all too high by a similar amount can be corrected. These are too high by anything from 23 to 190 °C.

**Repeat runs are unlikely to change that.** If the readings so far are typical, the chance of still passing is 0.5% if they differ by 40 °C from run to run, and 1.9% if they differ by 80 °C. The second runs will show how much they really differ. This forecast is not part of the pass mark.

### Reading Tg from a run

The volume of the block shrinks along one straight line when it is liquid and along a flatter one when it is glass. Tg is where the two lines meet. Hot liquids curve away from a straight line, so the fit uses only temperatures within 200 °C of the bend. On made-up data with a known Tg, this lands within 20 °C.

## How it works

- **Forces:** OpenFF 2.3.0, with charges from its neural network. Simulated with OpenMM. One slow search in the charge step is skipped because it never finishes for long Kapton chains. The charges are identical without it, and a test checks this.
- **Block:** 10 chains of about 600 atoms, each built one unit at a time with random twists. Every settled block is checked for bonds passing through rings.
- **Settling:** squeezed to 50,000 bar and back, hot and cold in turn. This is a simplified form of a [published 21-step method](https://doi.org/10.1021/ma200345v).
- **Time step:** 2 femtoseconds at every temperature. Steps of 4 femtoseconds run faster (about 372 nanoseconds a day) and gave the same density at 625 °C, but the first attempt at stage 1 crashed with them. In a block overheated to 1,000 and 1,400 °C, 4 femtoseconds crashed in 4 of 4 tries and 2 femtoseconds in 0 of 4.
- **Crashes:** a step that crashes is tried again from the last saved temperature, up to three times, and the number of crashes is saved with the result.

## Running it

```bash
uv sync --extra md
uv run python -m polyshield.simulate liquids   # about 7 minutes
uv run python -m polyshield.simulate speed     # about 10 minutes
uv run python -m polyshield.simulate steps     # about 3 minutes
caffeinate -i uv run python -m polyshield.cooling known --hours 8   # stage 1. Run again to carry on
uv run python -m polyshield.cooling report     # Tg of every finished run
```

Stage 1 saves after every temperature, so it can be stopped at any time and loses at most about 10 minutes. It stops by itself when the time is up, the charger is unplugged or the Mac slows down from heat. To stop it by hand, create the file `local/simulations/stop`. `caffeinate` keeps a Mac awake while it runs, as long as the lid is open.

`platform` in `config.yaml` chooses the graphics chip: `OpenCL` on a Mac, `CUDA` on a cluster.
