"""Other methods of analysis, mpralm and MPRAnalyze: their input, and how far they agree with `mprasuite model`."""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path

import pandas as pd

from .. import rcompat


def read_summary(path: str | Path) -> dict:
    """{id}.model.json of the model step."""
    try:
        return json.loads(Path(path).read_text())
    except ValueError as exc:
        raise ValueError(f"{path} is not valid JSON: {exc}") from exc


@rcompat.names_damaged_file
def read_table(path: str | Path, dtype=None) -> pd.DataFrame:
    """A table with a header. pandas takes one that is cut off for a complete one. IDs are text, also if they look like numbers."""
    with rcompat.open_text(path) as fh:
        text = fh.read()
    if text.count("\n") < 1 or not text.endswith("\n"):
        raise ValueError(f"{path} is damaged or incomplete: it {'ends within a line' if text else 'is empty'}")
    return pd.read_csv(io.StringIO(text), sep="\t", low_memory=False, quoting=csv.QUOTE_NONE, dtype=dtype or {"ID": str})
