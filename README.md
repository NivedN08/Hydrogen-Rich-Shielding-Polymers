# Heat-resistant, hydrogen-rich polymers for radiation shielding

**Question:** can a generative model find polymers with a better balance of hydrogen content and heat resistance than screening existing ones?

Hydrogen-rich polymers such as polyethylene are good shields against neutrons and space radiation, but most soften at low temperatures. Polymers with more hydrogen tend to have a lower glass transition temperature (Tg), so the two goals compete.

> **Status:** version 2 is in progress. The shielding calculator, the measured data and the [Tg model](TG_MODEL.md) are ready, and all three [generator](GENERATOR.md) training runs are done. The [search](LOOP.md) for new polymers is finished: the generator that takes a request and learns found more promising polymers than any other method, but most would be hard to make, and among the rest its advantage is mainly variety. There are 34 [leads](LEADS.md), each with a [proposed route](ROUTES.md) for making it. Their Tg values are predictions, not measurements.
>
> **If you used version 1** (*Closed-Loop Deep Generative Framework for Radiation-Resistant Polymer Inverse Design*): it had serious errors, and its results should not be used. [AUDIT.md](AUDIT.md) explains what was wrong. The original files are in [`archive_v1/`](archive_v1) and under the [`v1` tag](https://github.com/NivedN08/Hydrogen-Rich-Shielding-Polymers/tree/v1).

## Contents

| Path | What it is |
|---|---|
| `config.yaml` | Every setting, in one place |
| `src/polyshield/` | Version 2 code |
| `TG_MODEL.md` | How accurate the Tg model is, and where not to trust it |
| `GENERATOR.md` | How new polymers are written and counted |
| `LOOP.md` | How the search for better polymers works, how methods were compared, and the results |
| `LEADS.md` | The 34 leads, how they were chosen, and how they compare with known materials |
| `ROUTES.md` | How each lead could be made from known compounds |
| `SIMULATION.md` | Checking Tg by simulation: speed test, the known polymers to run first, and the pass mark |
| `results/` | Generated numbers and the checks on each lead, with no individual PolyInfo values |
| `scripts/` | Rebuilds the NIST table |
| `DOWNLOADS.md` | Large files fetched for the project, and which are safe to delete |
| `audit/` | Script and results behind AUDIT.md |
| `tests/` | Tests |
| `archive_v1/` | Version 1, unchanged |

## Setup

Needs [uv](https://docs.astral.sh/uv/) and Python 3.12.

```bash
uv sync
uv run pytest
```

The steps below also need the datasets, which are not in this repository. Put them in the folders named in `config.yaml`, then run:

```bash
uv run python audit/reproduce_v1.py      # recheck version 1
uv run python -m polyshield.measured     # build the measured Tg table

# test the Tg models (about 45 minutes on a laptop; can be stopped and resumed)
uv run python -m polyshield.compare_tg forest_v1
uv run python -m polyshield.compare_tg boosting
uv run python -m polyshield.compare_tg gaussian
uv run python -m polyshield.compare_tg gaussian --without-flagged
uv run python -m polyshield.compare_tg summary

uv run python -m polyshield.build_tg     # build the steering and judge models
```

## Data sources

- **Measured Tg, PolyInfo:** a public copy of a table of median Tg values. The values come from [PolyInfo](https://polymer.nims.go.jp/), run by NIMS, whose terms do not allow the data to be passed on, so the file is not included here. Many of the same values are in the [PolyMetriX dataset](https://doi.org/10.5281/zenodo.15210035), where they are labelled GREA.
- **Measured Tg, Bicerano:** from [Choi et al., *Scientific Data* 2024](https://doi.org/10.1038/s41597-024-03212-4), which describes them as experimentally verified.
- **JCIM table:** from the same paper, which describes its Tg values as machine-derived. It is not used for training.
- **PI1M:** about one million machine-generated polymers, from [Ma and Luo](https://github.com/RUIMINMA1996/PI1M).

## Author

Nived Nandakumar
