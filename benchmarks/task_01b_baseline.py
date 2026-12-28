"""Load the audited production baseline from local Git without a checkout."""
from functools import cache
from pathlib import Path
import subprocess
import sys
from types import ModuleType

ROOT = Path(__file__).resolve().parents[1]
BASELINE = "3f54391daa59d2a6173150a5780585a40856c17f"


@cache
def source(name):
    if name not in {"qcore", "qcore_studio", "qcore_alpha"}:
        raise ValueError(f"Unknown baseline entry point: {name}")
    return subprocess.check_output(["git", "show", f"{BASELINE}:{name}.py"], cwd=ROOT)


@cache
def load(name):
    module = ModuleType(f"_qcore_task01_baseline_{name}")
    module.__file__ = f"{BASELINE}:{name}.py"
    sys.modules[module.__name__] = module
    try:
        exec(compile(source(name), module.__file__, "exec"), module.__dict__)
    except Exception:
        del sys.modules[module.__name__]
        raise
    return module
