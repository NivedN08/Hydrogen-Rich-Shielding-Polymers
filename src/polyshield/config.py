"""Load config.yaml, the single source of settings."""

import os
from functools import lru_cache
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


@lru_cache(maxsize=1)
def load():
    with open(ROOT / "config.yaml") as f:
        return yaml.safe_load(f)


def data_path(key):
    """Absolute path of a dataset named in the config's data section."""
    data = load()["data"]
    if key == "v1_table":
        return (ROOT / data[key]).resolve()
    root = Path(os.environ.get("POLYSHIELD_DATA", ROOT / data["root"]))
    return (root / data[key]).resolve()


def local_dir():
    path = ROOT / load()["data"]["local_dir"]
    path.mkdir(exist_ok=True)
    return path
