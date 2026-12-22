# Heat-resistant, hydrogen-rich polymers for radiation shielding

**Question:** can a generative model find polymers with a better balance of hydrogen content and heat resistance than screening existing ones?

Hydrogen-rich polymers such as polyethylene are good shields against neutrons and space radiation, but most soften at low temperatures. Polymers with more hydrogen tend to have a lower glass transition temperature (Tg), so the two goals compete.

> **Status:** version 2 is in progress. The shielding calculator and the measured data are ready, but there are no design results yet.
>
> **If you used version 1** (*Closed-Loop Deep Generative Framework for Radiation-Resistant Polymer Inverse Design*): it had serious errors, and its results should not be used. [AUDIT.md](AUDIT.md) explains what was wrong. The original files are in [`archive_v1/`](archive_v1) and under the [`v1` tag](https://github.com/NivedN08/Radiation-Resistant-Polymer-Design/tree/v1).

## Contents

| Path | What it is |
|---|---|
| `config.yaml` | Every setting, in one place |
| `src/polyshield/` | Version 2 code |
| `results/` | Generated numbers, totals only |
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
```

PolyInfo data cannot be shared here because its terms do not allow it. Request access from [NIMS](https://polymer.nims.go.jp/).

## Author

Nived Nandakumar
