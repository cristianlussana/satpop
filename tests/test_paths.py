import pytest

from satpop import paths

L = "/lustre/storeB/project/metkl"


@pytest.fixture(autouse=True)
def clean(monkeypatch):
    for v in ("SATPOP_SCRATCH", "SATPOP_ARCHIVE"):
        monkeypatch.delenv(v, raising=False)


@pytest.mark.parametrize("user, root", [("senorge2", "senorge2"), ("klinogrid", "klinogrid"),
                                        ("someone_else", "senorge2")])
def test_scratch_follows_user(monkeypatch, user, root):
    monkeypatch.setenv("USER", user)
    assert paths.scratch("cmsaf_test") == f"{L}/{root}/tmp/cmsaf_test"
    # the archive and the logs belong to senorge2, whoever runs the code
    assert paths.archive("sarah3") == f"{L}/senorge2/archive/sarah3/original_bigeu"
    assert paths.LOG_ROOT == f"{L}/senorge2/log/satpop"


def test_overrides(monkeypatch):
    monkeypatch.setenv("SATPOP_SCRATCH", "/some/where")
    monkeypatch.setenv("SATPOP_ARCHIVE", "/else")
    assert paths.scratch("x") == "/some/where/x"
    assert paths.archive("clara3") == "/else/clara3/original_bigeu"


def test_is_tmp():
    assert paths.is_tmp("/tmp/x") and paths.is_tmp("/var/tmp") and not paths.is_tmp(f"{L}/senorge2/tmp")
