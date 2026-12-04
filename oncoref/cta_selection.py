"""Compatibility shim for frozen legacy module ``oncoref.cta_selection`` (#756).

Implementation lives in :mod:`oncoref._legacy.cta_selection`; active target
selection lives in :mod:`oncoref.target_selection` and :mod:`oncoref.antigen_sets`.
"""

from __future__ import annotations

import importlib as _importlib
import sys as _sys
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from oncoref._legacy.cta_selection import *  # noqa: F403

_sys.modules[__name__] = _importlib.import_module("oncoref._legacy.cta_selection")
