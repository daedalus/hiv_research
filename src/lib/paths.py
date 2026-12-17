"""Project-wide filesystem locations.

Every track reads and writes through these constants, so ``data/`` and
``outputs/`` stay inside the repository regardless of the working directory.
"""
from __future__ import annotations

import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "outputs")


def ensure_dir(path: str) -> str:
    """Create ``path`` if needed and return it."""
    os.makedirs(path, exist_ok=True)
    return path
