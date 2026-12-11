"""Deprecated compatibility shim for frozen legacy module ``oncoref.cta`` (#756).

Deprecated: will be removed in oncoref 2.0.0. Use :mod:`oncoref.antigens` instead.
"""

from __future__ import annotations

import importlib as _importlib
import sys as _sys
from typing import TYPE_CHECKING

from .legacy import warn_legacy_api_access as _warn_legacy_api_access

if TYPE_CHECKING:
    from oncoref._legacy.cta import *  # noqa: F403

_warn_legacy_api_access("oncoref.cta", replacement="oncoref.antigens.table('CTA')", stacklevel=2)
_sys.modules[__name__] = _importlib.import_module("oncoref._legacy.cta")
