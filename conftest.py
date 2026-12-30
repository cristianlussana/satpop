"""Makes the package importable for pytest and keeps its temporary files off /tmp on PPI."""
import os

from satpop import paths


def pytest_configure(config):
    if config.option.basetemp:
        return
    if os.environ.get("SATPOP_SCRATCH") or os.path.isdir(paths.LUSTRE_USER_ROOT):
        base = paths.scratch("pytest_satpop")
        os.makedirs(os.path.dirname(base), exist_ok=True)
        config.option.basetemp = base
