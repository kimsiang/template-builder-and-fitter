"""Shared conversion for ordered, real one-dimensional sample sequences."""

from collections.abc import Mapping, Set
from math import isfinite


def _samples(values, name="trace"):
    if isinstance(values, (str, bytes, Mapping, Set)) or getattr(values, "ndim", 1) != 1:
        raise ValueError(f"{name} must be a sequence of real numbers")
    try:
        result = []
        for v in values:
            # Some array libraries silently discard imaginary components or
            # squeeze length-one dimensions when a sample is cast to float.
            if type(v) is not float and type(v) is not int:
                if getattr(v, "ndim", 0) or getattr(getattr(v, "dtype", None), "kind", None) == "c":
                    raise ValueError
            result.append(float(v))
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError(f"{name} must be a sequence of real numbers") from exc
    if not all(map(isfinite, result)):
        raise ValueError(f"{name} must contain only finite values")
    return result
