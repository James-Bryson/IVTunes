"""Run the tests without pytest: python tests/run.py"""
import importlib.util
import os
import sys
import traceback
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), HERE]

passed = failed = skipped = 0
for name in sorted(f for f in os.listdir(HERE) if f.startswith("test_") and f.endswith(".py")):
    spec = importlib.util.spec_from_file_location(name[:-3], os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for test in sorted(t for t in dir(module) if t.startswith("test_")):
        try:
            getattr(module, test)()
            passed += 1
            print(f"pass  {name}::{test}")
        except unittest.SkipTest as e:
            skipped += 1
            print(f"skip  {name}::{test} ({e})")
        except Exception:
            failed += 1
            print(f"FAIL  {name}::{test}")
            traceback.print_exc()
print(f"\n{passed} passed, {failed} failed, {skipped} skipped")
sys.exit(1 if failed else 0)
