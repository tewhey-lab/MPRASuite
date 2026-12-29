"""MPRASuite: barcode-oligo matching, barcode counting and MPRA modelling."""

from __future__ import annotations

import json
import math
import numbers

__version__ = "2.0.0.dev0"


def _sanitize_json(value):
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, numbers.Integral):
        return int(value)
    if isinstance(value, numbers.Real):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, dict):
        return {k: _sanitize_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_sanitize_json(v) for v in value]
    return value


def dumps_json(content) -> str:
    """Serialize `content` as strict RFC 8259 JSON, mapping non-finite floats to null."""
    return json.dumps(_sanitize_json(content), indent=2, allow_nan=False) + "\n"
