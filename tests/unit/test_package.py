"""Smoke test that the source package can be imported."""

import linktothevast


def test_package_version_is_available() -> None:
    assert linktothevast.__version__ == "0.1.0"
