"""Where satpop writes scratch, test output, logs and archives.

satpop runs on PPI as user senorge2, like ERA5 in gradpop: archives, logs and the
Data Store credentials belong to senorge2. Scratch follows the user running the code,
so the tests also work for klinogrid (who applies and pushes the patches).

Rule: never /tmp (on the PPI login nodes it is part of a small root disk shared by
all users). Everything goes to Lustre; override scratch with SATPOP_SCRATCH and the
archive root with SATPOP_ARCHIVE.
"""
from __future__ import annotations

import getpass
import os

_LUSTRE = "/lustre/storeB/project/metkl"
OWNER = "senorge2"
LUSTRE_ROOTS = {u: os.path.join(_LUSTRE, u) for u in ("senorge2", "klinogrid")}

ARCHIVE_ROOT = os.path.join(LUSTRE_ROOTS[OWNER], "archive")
LOG_ROOT = os.path.join(LUSTRE_ROOTS[OWNER], "log", "satpop")


def user_root(user: str | None = None) -> str:
    """Lustre root of `user` (default: the current user); senorge2 if unknown."""
    user = user or os.environ.get("USER") or getpass.getuser()
    return LUSTRE_ROOTS.get(user, LUSTRE_ROOTS[OWNER])


def scratch_dir() -> str:
    return os.environ.get("SATPOP_SCRATCH") or os.path.join(user_root(), "tmp")


def scratch(*parts) -> str:
    return os.path.join(scratch_dir(), *parts)


def archive(dataset: str) -> str:
    """Archive of a dataset, e.g. archive('sarah3') -> .../senorge2/archive/sarah3/original_bigeu."""
    return os.path.join(os.environ.get("SATPOP_ARCHIVE") or ARCHIVE_ROOT, dataset, "original_bigeu")


def is_tmp(path) -> bool:
    """True for paths under /tmp or /var/tmp (refused by the scripts)."""
    p = os.path.realpath(path)
    return any(p == t or p.startswith(t + os.sep) for t in ("/tmp", "/var/tmp"))
