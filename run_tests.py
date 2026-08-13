#!/usr/bin/env python3
"""Run the bpy-free test suite.

    "C:\\Program Files\\Blender Foundation\\Blender 5.0\\5.0\\python\\bin\\python.exe" run_tests.py

Any Python 3.8+ with numpy works; using Blender's bundled interpreter tests the
exact numpy the add-on will run against.

Options:
    --integration <folder>   also run integration checks against a real ORCA
                             project folder (read-only)
    -v                       verbose
"""

from __future__ import annotations

import argparse
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "quantum_chem_renderer"))
sys.path.insert(0, os.path.join(HERE, "tests"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--integration", default=os.environ.get("QCR_TEST_PROJECT", ""),
                    help="path to a real ORCA project folder (read-only)")
    ap.add_argument("-v", "--verbose", action="store_true")
    ap.add_argument("-k", "--pattern", default="test_*.py")
    args = ap.parse_args()

    if args.integration:
        os.environ["QCR_TEST_PROJECT"] = args.integration

    try:
        import numpy  # noqa: F401
    except ImportError:
        print("numpy is required to run the tests", file=sys.stderr)
        return 2

    loader = unittest.TestLoader()
    suite = loader.discover(os.path.join(HERE, "tests"), pattern=args.pattern)
    runner = unittest.TextTestRunner(verbosity=2 if args.verbose else 1)
    result = runner.run(suite)

    print()
    print("=" * 64)
    print("tests run : %d" % result.testsRun)
    print("failures  : %d" % len(result.failures))
    print("errors    : %d" % len(result.errors))
    print("skipped   : %d" % len(result.skipped))
    print("=" * 64)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
