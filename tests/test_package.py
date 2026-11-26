"""Smoke test that the source package can be imported."""

import bioactivity_linker


def test_package_version_is_available() -> None:
    assert bioactivity_linker.__version__ == "0.1.0"
