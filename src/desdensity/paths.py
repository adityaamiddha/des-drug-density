"""Repository paths (overridable with environment variables)."""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("DESDENSITY_DATA", ROOT / "data"))
RESULTS_DIR = Path(os.environ.get("DESDENSITY_RESULTS", ROOT / "results"))
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
