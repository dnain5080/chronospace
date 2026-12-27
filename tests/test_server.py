"""The search server, tested offline with a stand-in for the archive's image list."""
import json
import threading
import urllib.error
import urllib.request
from functools import partial
from http.server import ThreadingHTTPServer

import pytest

import server.__main__ as srv


@pytest.fixture(scope="module")
def base():
    s = ThreadingHTTPServer(("127.0.0.1", 0), partial(srv.Handler, directory="web/public"))
    threading.Thread(target=s.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{s.server_port}"
    s.shutdown()


def get(url):
    try:
        with urllib.request.urlopen(url) as r:
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.read()


@pytest.mark.parametrize("query,word", [
    ("ra=999&dec=0&size=0.1&band=5", "ra"), ("ra=nan&dec=0&size=0.1&band=5", "ra"), ("dec=0&size=0.1&band=5", "ra"),
    ("ra=1&dec=-91&size=0.1&band=5", "dec"), ("ra=1&dec=0&size=0.9&band=5", "size"), ("ra=1&dec=0&size=0.1&band=7", "band"),
])
def test_bad_input_is_refused_with_a_reason(base, query, word, monkeypatch):
    monkeypatch.setattr(srv.irsa, "search", lambda *a: pytest.fail("should not reach the archive"))
    code, body = get(f"{base}/api/search?{query}")
    assert code == 400 and word in json.loads(body)["error"]


def test_only_listed_images_can_be_fetched(base, monkeypatch):
    monkeypatch.setattr(srv.irsa, "search", lambda *a: [])
    monkeypatch.setattr(srv.irsa, "download", lambda *a: pytest.fail("should not download"))
    code, _ = get(f"{base}/api/frame?ra=12.5&dec=1&size=0.1&band=5&id=http://evil.example/x.fits")
    assert code == 400


def test_archive_failure_is_reported(base, monkeypatch):
    def broken(*a):
        raise OSError("down")
    monkeypatch.setattr(srv.irsa, "search", broken)
    code, body = get(f"{base}/api/search?ra=13.5&dec=1&size=0.1&band=5")
    assert code == 502 and "archive" in json.loads(body)["error"]


def test_static_files_stay_inside_the_site_folder(base):
    assert get(f"{base}/data/index.json")[0] == 200
    assert get(f"{base}/../../requirements.txt")[0] == 404
    assert get(f"{base}/%2e%2e/%2e%2e/requirements.txt")[0] == 404


@pytest.mark.parametrize("query", ["track?ra=1&dec=2", "track?ra=1&dec=2&at=nan", "visits?ra=400&dec=0", "find?name=", "find?name=%3Cscript%3E"])
def test_tracking_refuses_bad_input(base, query, monkeypatch):
    monkeypatch.setattr(srv.irsa, "search", lambda *a: pytest.fail("should not reach the archive"))
    monkeypatch.setattr(srv.most, "find", lambda *a: pytest.fail("should not reach JPL"))
    assert get(f"{base}/api/{query}")[0] == 400


def test_a_time_without_a_visit_is_explained(base, monkeypatch):
    monkeypatch.setattr(srv.irsa, "search", lambda *a: [])
    code, body = get(f"{base}/api/track?ra=14.5&dec=1&at=61000")
    assert code == 400 and "no visit" in json.loads(body)["error"]


def test_live_pictures_cannot_escape_their_folder(base):
    for path in ("live/../../../README.md", "live/%2e%2e/00-image.png", "live/x/00-image.png", "live/1_2_3/catalog.json"):
        assert get(f"{base}/{path}")[0] == 404
