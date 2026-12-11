"""Offline checks for the Matomo tracking parameters (no Matomo, no Streamlit session)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import analytics  # noqa: E402

HEADERS = {
    "Host": "linktothevast.example.org",
    "User-Agent": "Mozilla/5.0 Test",
    "Accept-Language": "de-DE,de;q=0.9",
    "X-Forwarded-For": "203.0.113.7, 172.18.0.5",
}


def test_tracking_is_off_without_site_id(monkeypatch):
    monkeypatch.setenv("MATOMO_URL", "http://matomo/matomo.php")
    monkeypatch.delenv("MATOMO_SITE_ID", raising=False)
    assert analytics.settings() is None
    monkeypatch.setenv("MATOMO_SITE_ID", "1")
    assert analytics.settings() == ("http://matomo/matomo.php", "1", "")


def test_client_ip_is_the_first_forwarded_address():
    assert analytics.client_ip(HEADERS) == "203.0.113.7"
    assert analytics.client_ip({}) is None


def test_page_view_without_token_sends_no_ip():
    params = analytics.build_params(
        "1",
        url="https://linktothevast.example.org/molecules",
        visitor_id="0123456789abcdef",
        action_name="Molecules",
        headers=HEADERS,
    )
    assert params["idsite"] == "1" and params["rec"] == "1"
    assert params["action_name"] == "Molecules"
    assert params["_id"] == "0123456789abcdef"
    assert params["ua"] == "Mozilla/5.0 Test" and params["lang"].startswith("de-DE")
    assert "cip" not in params and "token_auth" not in params and "uid" not in params


def test_token_adds_the_visitor_ip_and_login_the_user():
    params = analytics.build_params(
        "1",
        url="https://x/",
        visitor_id="0123456789abcdef",
        user="alice",
        headers=HEADERS,
        token="secret",
        event=("auth", "login", None),
    )
    assert params["cip"] == "203.0.113.7" and params["token_auth"] == "secret"
    assert params["uid"] == "alice"
    assert (params["e_c"], params["e_a"]) == ("auth", "login") and "e_n" not in params
    assert "action_name" not in params


def test_do_not_track_and_global_privacy_control_are_respected():
    assert not analytics.asks_not_to_be_tracked(HEADERS)
    assert analytics.asks_not_to_be_tracked({**HEADERS, "DNT": "1"})
    assert analytics.asks_not_to_be_tracked({**HEADERS, "sec-gpc": "1"})
    assert not analytics.asks_not_to_be_tracked({**HEADERS, "DNT": "0"})
