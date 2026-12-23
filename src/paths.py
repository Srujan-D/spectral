"""Resolve build outputs independently of the calling process's working directory."""

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("SPECTRAL_BUILD_DIR", ROOT / "build")).resolve()
RUN = BUILD / "runs"
WEIGHTS = ROOT / "examples" / "weights.txt"


def library(mode):
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    return str(BUILD / f"lib{mode}{suffix}")
