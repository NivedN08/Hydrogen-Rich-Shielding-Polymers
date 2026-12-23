# Downloaded files

Files fetched for this project are kept in the `downloads/` folder next to this repository, not in it. Each one is listed here so it can be deleted and fetched again. Any single file over 500 MB needs approval first.

| File | Size | Used for | Safe to delete? |
|---|---|---|---|
| `ORNL-1843_neutron_removal_1955.pdf` | 49.9 MB | Neutron removal values, Tables 2 and 3 (pages 22–23) | Yes. The values are in `src/polyshield/data/neutron_removal_ornl1843.csv` |

## Sources

**`ORNL-1843_neutron_removal_1955.pdf`**
- G. T. Chapman and C. L. Storrs, *Effective Neutron Removal Cross Sections for Shielding*, Oak Ridge National Laboratory, ORNL-1843, September 1955. DOI: [10.2172/2565420](https://doi.org/10.2172/2565420)
- Fetched 2026-12-22 from https://www.osti.gov/servlets/purl/2565420
- SHA-256: `d4db74ee2b00bd243faabd216203f7fb21a3ce9969ed89666c293f464fac4e57`

To fetch it again, from the repository folder:

```bash
curl -L -o ../downloads/ORNL-1843_neutron_removal_1955.pdf https://www.osti.gov/servlets/purl/2565420
```

## Other large folders

| Folder | Size | Safe to delete? |
|---|---|---|
| `repo/.venv/` | about 1.2 GB, including the simulation packages (a 110 MB download) | Yes. `uv sync --extra md` rebuilds it |
| `repo/local/` | about 520 MB, more once the generator is trained | Mostly. `measured_tg.csv`, `tg_*` and `models/` can be rebuilt with the steps in the README, which take about an hour. Keep `polyinfo_values_to_check.csv`, which holds hand-checked notes |
| `data/` | about 490 MB | No. The code reads these files, and the PolyInfo table can't be shared from here |

NIST values were read from web pages, so there is no file to keep. `scripts/fetch_xcom.py` fetches them again.
