# Checking Tg by simulation

The Tg values of the [leads](LEADS.md) come from a model trained on measured polymers. Simulating a polymer atom by atom is a separate check that uses no Tg data at all: heat a block, cool it, and see at what temperature it stops shrinking like a liquid.

> **Status:** only the speed test is done. No Tg has been simulated yet, for any polymer.

## What the speed test showed

**An M2 MacBook Pro can do this.** It simulates about 306 nanoseconds a day for a block of 6,100 atoms (10 chains of polystyrene, 38 units each).

**The forces look right for simple liquids.** These two are built like parts of the leads. Densities are in g/cm³:

| Liquid | Measured | Older version (2.2.1) | Version used (2.3.0) |
|---|---|---|---|
| Ethylbenzene, 25 °C | 0.863 | 0.844 (−2%) | 0.869 (+1%) |
| tert-Butylbenzene, 20 °C | 0.867 | 0.868 (0%) | 0.891 (+3%) |

Version 2.3.0 is used because it was made for the charge model used here, not because it fits these two liquids better.

**The polystyrene block is still too light.** It came out at 0.99 g/cm³ at 25 °C, and the measured value is [1.04–1.065](https://srd.nist.gov/jpcrdreprint/1.555663.pdf). Its density when hot was steady, so the likely cause is cooling: this test cooled it by about 300 °C in 0.3 nanoseconds. The real runs would be about 40 times slower. The first of them will show whether that closes the gap. A density within 2% of the real one [matters for an accurate Tg](https://doi.org/10.1039/D2SM00851C).

## How long the full check would take

One run is about 27 nanoseconds: 2 to settle the block, then 25 steps of 25 °C at 1 nanosecond each. At the speed above, that is about 2.1 hours.

| Stage | Runs | Time on the Mac |
|---|---|---|
| 1. Five known polymers, 3 runs each | 15 | about 32 hours |
| 2. The seven easiest leads, 3 runs each | 21 | about 44 hours |
| 2. The same with 10 runs each | 70 | about 148 hours |

- **Known polymers go first.** Published errors range from [under 10 to about 100 °C](https://doi.org/10.1021/acs.iecr.3c03038), depending on the polymer. If the simulation can't put known polymers in the right order, it says nothing about the leads, and stage 2 should not be run.
- **Three runs give only a rough answer.** One study needed [at least 10 runs](https://doi.org/10.1021/acs.jctc.4c01364) to pin Tg down to within 20 °C, with about 6 nanoseconds at each temperature. That would be better suited to a cluster.

## How it works

- **Forces:** OpenFF 2.3.0, with charges from its neural network. Simulated with OpenMM.
- **Block:** 10 chains of about 600 atoms, folded at random.
- **Settling:** squeezed to 50,000 bar and back, hot and cold in turn. This is a simplified form of a [published 21-step method](https://doi.org/10.1021/ma200345v).
- **Time step:** 4 femtoseconds, using heavier hydrogens.

## Running it

```bash
uv sync --extra md
uv run python -m polyshield.simulate liquids   # about 5 minutes
uv run python -m polyshield.simulate speed     # about 10 minutes
```

`platform` in `config.yaml` chooses the graphics chip: `OpenCL` on a Mac, `CUDA` on a cluster.
