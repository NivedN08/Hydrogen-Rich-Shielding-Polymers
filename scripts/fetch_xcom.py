"""Rebuild src/polyshield/data/nist_xcom.csv from NIST XCOM (needs internet).

Values are total mass attenuation with coherent scattering, in cm2/g. The last
column leaves out coherent scattering and is only used to audit version 1.
Usage: python scripts/fetch_xcom.py [folder of saved XCOM pages, z<Z>.html]
"""

import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
from rdkit import Chem

from polyshield import config

URL = "https://physics.nist.gov/cgi-bin/Xcom/xcom3_1"
ELEMENTS = ["H", "Li", "B", "C", "N", "O", "F", "Na", "Si", "P", "S", "Cl", "K", "Ca", "Fe",
            "Co", "Ni", "Zn", "Ge", "As", "Se", "Br", "Cd", "Sn", "Te", "I", "Pb"]


def fetch(z, energies_mev):
    form = {"ZNum": z, "ZSym": "", "OutOpt": "PIC", "NumAdd": 1,
            "Energies": "\n".join(map(str, energies_mev)), "Output": "on",
            "WindowXmin": 0.001, "WindowXmax": 100000, "ResizeFlag": "on"}
    time.sleep(0.4)
    data = urllib.parse.urlencode(form).encode()
    with urllib.request.urlopen(URL, data=data, timeout=30) as page:
        return page.read().decode()


def parse(html, z, energies_mev):
    text = re.sub(r"<[^>]*>", " ", html)
    assert re.search(rf"Atomic Number\s*:\s*{z}\b", text), f"wrong element page for Z={z}"
    rows = {}
    for line in text.splitlines():
        numbers = re.findall(r"\d\.\d{3}E[+-]\d\d", line)
        if len(numbers) == 8:
            rows[float(numbers[0])] = numbers
    return [float(rows[e][6]) for e in energies_mev] + [float(rows[1.25][7])]


def main():
    saved = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    kev = config.load()["shielding"]["photon_energies_kev"]
    mev = [e / 1000 for e in kev]
    table = Chem.GetPeriodicTable()
    out = []
    for symbol in ELEMENTS:
        z = table.GetAtomicNumber(symbol)
        html = (saved / f"z{z}.html").read_text() if saved else fetch(z, mev)
        out.append([symbol, z, *parse(html, z, mev)])
    path = config.ROOT / "src/polyshield/data/nist_xcom.csv"
    pd.DataFrame(out, columns=["symbol", "z", *[f"kev_{e}" for e in kev],
                               "kev_1250_without_coherent"]).to_csv(path, index=False)
    print(path.read_text())


if __name__ == "__main__":
    main()
