"""Usage statistics for the public explorer, sent to a self-hosted Matomo (deploy/compose.yaml).

Streamlit loads its page once and then switches views over a WebSocket, so Matomo's
JavaScript snippet would only see the first page load. The explorer therefore reports to
Matomo's HTTP tracking API from the server instead: one page view per view a session opens,
and an event per login, failed login and logout. Nothing runs in the visitor's browser and
no cookie is set.

What is sent: the view's URL and title, a random visitor ID per Streamlit session (a new
one per browser tab or reload), the user name of a logged-in user (Matomo's user ID), the
browser's user agent and language, and the visitor's IP address from Caddy's
``X-Forwarded-For``. The IP is only accepted by Matomo with a token (``MATOMO_TOKEN``);
Matomo shortens it before storing (Administration > Privacy > Anonymize data).

Nothing is sent for browsers that ask not to be tracked (``DNT: 1`` or ``Sec-GPC: 1``)
or for a session whose visitor switched the statistics off on the Privacy page
(:func:`set_opt_out`; per session, as there is no cookie to remember it).

Off unless ``MATOMO_URL`` and ``MATOMO_SITE_ID`` are set. Requests run in a background
thread with a short timeout and failures are ignored: the explorer never waits for Matomo.
At most :data:`MAX_PENDING` requests wait at a time; beyond that they are dropped, so a slow
Matomo under many visitors can't fill the explorer's memory.
"""

from __future__ import annotations

import logging
import os
import secrets
import threading
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

log = logging.getLogger(__name__)

TIMEOUT_SECONDS = 3
MAX_PENDING = 1_000
_executor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="matomo")
_pending = threading.BoundedSemaphore(MAX_PENDING)
_dropped = 0


def submit(endpoint: str, params: dict[str, str], post=None) -> bool:
    """Queue one tracking request; False (and nothing queued) when :data:`MAX_PENDING`
    requests are already waiting."""
    global _dropped
    if not _pending.acquire(blocking=False):
        _dropped += 1
        if _dropped % 100 == 1:
            log.warning("Matomo is behind: %d tracking requests dropped so far", _dropped)
        return False
    future = _executor.submit(post or _post, endpoint, params)
    future.add_done_callback(lambda _: _pending.release())
    return True


def settings() -> tuple[str, str, str] | None:
    """(tracking endpoint, site ID, token) or None when tracking is off."""
    url = (os.environ.get("MATOMO_URL") or "").strip()
    site = (os.environ.get("MATOMO_SITE_ID") or "").strip()
    if not url or not site:
        return None
    return url, site, (os.environ.get("MATOMO_TOKEN") or "").strip()


def client_ip(headers: dict[str, str]) -> str | None:
    """The visitor's address: the first entry of ``X-Forwarded-For`` (set by Caddy)."""
    forwarded = headers.get("X-Forwarded-For") or headers.get("x-forwarded-for") or ""
    first = forwarded.split(",")[0].strip()
    return first or None


def asks_not_to_be_tracked(headers: dict[str, str]) -> bool:
    """Do Not Track or Global Privacy Control set in the browser."""
    lower = {k.lower(): v.strip() for k, v in headers.items()}
    return lower.get("dnt") == "1" or lower.get("sec-gpc") == "1"


def build_params(
    site_id: str,
    *,
    url: str,
    visitor_id: str,
    action_name: str | None = None,
    user: str | None = None,
    headers: dict[str, str] | None = None,
    token: str = "",
    event: tuple[str, str, str | None] | None = None,
) -> dict[str, str]:
    """Parameters of one tracking request (Matomo's HTTP tracking API)."""
    headers = headers or {}
    params = {
        "idsite": site_id,
        "rec": "1",
        "apiv": "1",
        "send_image": "0",
        "rand": secrets.token_hex(4),
        "url": url,
        "_id": visitor_id,
    }
    if action_name:
        params["action_name"] = action_name
    if user:
        params["uid"] = user
    if ua := headers.get("User-Agent") or headers.get("user-agent"):
        params["ua"] = ua
    if lang := headers.get("Accept-Language") or headers.get("accept-language"):
        params["lang"] = lang
    if token and (ip := client_ip(headers)):
        params["token_auth"] = token
        params["cip"] = ip
    if event:
        category, action, name = event
        params["e_c"] = category
        params["e_a"] = action
        if name:
            params["e_n"] = name
    return params


def _post(endpoint: str, params: dict[str, str]) -> None:
    data = urllib.parse.urlencode(params).encode()
    request = urllib.request.Request(endpoint, data=data, method="POST")
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT_SECONDS) as response:
            response.read()
    except Exception as error:  # noqa: BLE001 - statistics must never break the explorer
        log.warning("Matomo request failed: %s", error)


def _session() -> tuple[dict, str, str, dict[str, str]]:
    """Streamlit session state, visitor ID, page URL base and request headers."""
    import streamlit as st

    state = st.session_state
    if "_matomo_visitor" not in state:
        state["_matomo_visitor"] = secrets.token_hex(8)
    headers = dict(st.context.headers)
    host = headers.get("Host") or headers.get("host") or "localhost"
    return state, state["_matomo_visitor"], f"https://{host}/", headers


def _send(action_name: str | None, path: str, event=None) -> None:
    config = settings()
    if config is None:
        return
    endpoint, site_id, token = config
    state, visitor, base, headers = _session()
    if state.get("_matomo_opt_out") or asks_not_to_be_tracked(headers):
        return
    params = build_params(
        site_id,
        url=base + path.lstrip("/"),
        visitor_id=visitor,
        action_name=action_name,
        user=state.get("auth_user"),
        headers=headers,
        token=token,
        event=event,
    )
    submit(endpoint, params)


def track_page(title: str, path: str) -> None:
    """A page view, once per view a session opens (Streamlit reruns on every click)."""
    if settings() is None:
        return
    import streamlit as st

    key = (title, path, st.session_state.get("auth_user"))
    if st.session_state.get("_matomo_page") == key:
        return
    st.session_state["_matomo_page"] = key
    _send(title, path)


def track_event(category: str, action: str, name: str | None = None) -> None:
    """An event such as a login (``track_event("auth", "login")``)."""
    import streamlit as st

    path = st.session_state.get("_matomo_page", ("", "", None))[1]
    _send(None, path, event=(category, action, name))


def opted_out() -> bool:
    """Whether this session is left out (switch on the Privacy page, DNT or GPC)."""
    import streamlit as st

    return bool(st.session_state.get("_matomo_opt_out")) or asks_not_to_be_tracked(
        dict(st.context.headers)
    )


def set_opt_out(value: bool) -> None:
    import streamlit as st

    st.session_state["_matomo_opt_out"] = value
