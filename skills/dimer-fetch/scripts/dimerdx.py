#!/usr/bin/env python3
"""
Launcher for the dimer diagnostic pipeline (`insightfold.dimer_pipeline`).

Identical in every skill folder, so a skill can be copied on its own. It looks
for the `insightfold` package in three places, in order:

1. already importable (installed, or on PYTHONPATH);
2. `$INSIGHTFOLD_SRC`, the path to a checkout's `src/` directory;
3. `../../../src` relative to this file, which is where it sits inside the
   InsightFold repository.

Usage: python scripts/dimerdx.py <subcommand> [args]   (try --help)
"""
import importlib.util
import os
import sys
from pathlib import Path

if importlib.util.find_spec("insightfold") is None:
    candidates = [os.environ.get("INSIGHTFOLD_SRC"), Path(__file__).resolve().parents[3] / "src"]
    for candidate in candidates:
        if candidate and (Path(candidate) / "insightfold" / "dimer_pipeline.py").exists():
            sys.path.insert(0, str(candidate))
            break
    else:
        sys.exit("insightfold not found. Clone https://github.com/PDBeurope/InsightFold and set "
                 "INSIGHTFOLD_SRC=<checkout>/src, or add that directory to PYTHONPATH.")

from insightfold.dimer_pipeline import main

sys.exit(main())
