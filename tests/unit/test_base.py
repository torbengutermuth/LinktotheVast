"""Release manifests and release-label resolution."""

import json

import pytest

from bioactivity_linker.ingestion.base import Manifest, resolve_release, utc_today


def test_manifest_round_trip(tmp_path):
    manifest = Manifest.load_or_create(tmp_path, source="pdb", release="r1")
    assert not manifest.complete and not manifest.is_done("ccd")
    manifest.record("ccd", status="complete", sha256="abc")
    manifest.mark_complete()

    reopened = Manifest.load_or_create(tmp_path, source="pdb", release="r1")
    assert reopened.complete
    assert reopened.is_done("ccd")
    assert reopened.items["ccd"]["sha256"] == "abc"
    assert not list(tmp_path.glob("*.tmp"))


def test_manifest_refuses_other_release(tmp_path):
    Manifest.load_or_create(tmp_path, source="pdb", release="r1")
    with pytest.raises(ValueError):
        Manifest.load_or_create(tmp_path, source="chembl", release="r1")


def _release(root, name, complete):
    (root / name).mkdir(parents=True)
    (root / name / "manifest.json").write_text(json.dumps({"complete": complete}))


def test_resolve_release_prefers_explicit(tmp_path):
    assert resolve_release(tmp_path, "x") == "x"


def test_resolve_release_resumes_latest_incomplete(tmp_path):
    _release(tmp_path, "2026-01-01", True)
    _release(tmp_path, "2026-02-01", False)
    assert resolve_release(tmp_path, None) == "2026-02-01"


def test_resolve_release_starts_new_when_latest_complete(tmp_path):
    _release(tmp_path, "2026-01-01", False)
    _release(tmp_path, "2026-02-01", True)
    assert resolve_release(tmp_path, None) == utc_today()
    assert resolve_release(tmp_path / "missing", None) == utc_today()
