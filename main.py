#!/usr/bin/env python3
"""Run the pipeline from a checkout, without installing it.

    python main.py --config Experiments/MPRA_3/experiment.toml --steps all

Identical to the `mpra` command that `pip install` provides; this exists so
the repo works the moment it is cloned.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from mpra.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
