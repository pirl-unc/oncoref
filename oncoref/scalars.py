# Licensed under the Apache License, Version 2.0.
"""Shared scalar cleaning and validation for table cells and numeric parameters.

Table cells read from pandas can be ``None``, ``NaN``, ``pd.NA``, or ``±inf``, and
``str(float("nan"))`` silently produces the text ``"nan"``. Numeric thresholds passed
by callers can be ``NaN`` (which makes every ``>=`` comparison false), ``±inf``, or
``bool`` (a subclass of ``int``). These functions give every module one definition
of "missing", "text", and "valid threshold" so the checks don't drift.
"""

from __future__ import annotations

import math
import numbers

import pandas as pd

__all__ = [
    "clean_text",
    "finite_number",
    "is_missing",
    "whole_number",
]


def is_missing(value: object) -> bool:
    """Return ``True`` for ``None``, ``NaN``, ``pd.NA``, or ``pd.NaT`` scalars.

    Parameters
    ----------
    value
        Any scalar (non-scalars such as lists are never missing).

    Returns
    -------
    bool
    """
    if value is None:
        return True
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def clean_text(value: object) -> str:
    """Return stripped text, or ``""`` for missing values (never the string ``"nan"``).

    Parameters
    ----------
    value
        A table cell or other scalar.

    Returns
    -------
    str
    """
    return "" if is_missing(value) else str(value).strip()


def finite_number(
    value: object,
    name: str,
    *,
    minimum: float | None = None,
    maximum: float | None = None,
    strict_minimum: bool = False,
) -> float:
    """Validate a real, finite, non-boolean number and return it as ``float``.

    Parameters
    ----------
    value
        Candidate number.
    name
        Parameter name used in error messages.
    minimum, maximum
        Optional inclusive bounds (``minimum`` is exclusive when ``strict_minimum``).
    strict_minimum
        Require ``value > minimum`` instead of ``value >= minimum``.

    Returns
    -------
    float

    Raises
    ------
    ValueError
        If ``value`` is boolean, non-numeric, ``NaN``, ``±inf``, or out of bounds.
    """
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise ValueError(f"{name} must be a real number, got {value!r}")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite, got {value!r}")
    if minimum is not None:
        if strict_minimum and number <= minimum:
            raise ValueError(f"{name} must be > {minimum:g}, got {value!r}")
        if not strict_minimum and number < minimum:
            raise ValueError(f"{name} must be >= {minimum:g}, got {value!r}")
    if maximum is not None and number > maximum:
        raise ValueError(f"{name} must be <= {maximum:g}, got {value!r}")
    return number


def whole_number(value: object, name: str, *, minimum: int | None = None) -> int:
    """Validate a non-boolean integer (``3`` or ``3.0``) and return it as ``int``.

    Parameters
    ----------
    value
        Candidate count.
    name
        Parameter name used in error messages.
    minimum
        Optional inclusive lower bound.

    Returns
    -------
    int

    Raises
    ------
    ValueError
        If ``value`` is boolean, non-integral, non-finite, or below ``minimum``.
    """
    number = finite_number(value, name)
    if number != math.floor(number):
        raise ValueError(f"{name} must be a whole number, got {value!r}")
    count = int(number)
    if minimum is not None and count < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {value!r}")
    return count
