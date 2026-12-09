# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Run the laboratory and print the measured claims table.

    python -m bee_superposition_microtubule
"""

from __future__ import annotations

import sys

from .lab import evaluate_all, repeat_20seeds, repeat_headline, report


def main(argv: list[str] | None = None) -> int:
    results = evaluate_all()
    repeat = repeat_headline()
    repeat20 = repeat_20seeds()
    print(report(results, repeat=repeat, repeat20=repeat20))
    return 0


if __name__ == "__main__":
    sys.exit(main())
