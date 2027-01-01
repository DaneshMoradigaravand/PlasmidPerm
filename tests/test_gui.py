"""The desktop launcher: ports, logging, and starting without a window.

The launcher is the part a user meets first and the part with no terminal to
complain in, so the pieces that decide whether the window ever appears are
tested here rather than left to the installer run.
"""

from __future__ import annotations

import socket
import sys
import threading
import time
import urllib.request

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("uvicorn")

from plasmidperm import gui  # noqa: E402


def test_log_file_follows_the_environment(monkeypatch, tmp_path):
    monkeypatch.setenv("PLASMIDPERM_LOG_FILE", str(tmp_path / "custom.log"))
    assert gui.log_file() == tmp_path / "custom.log"


def test_log_file_has_a_platform_default(monkeypatch):
    monkeypatch.delenv("PLASMIDPERM_LOG_FILE", raising=False)
    path = gui.log_file()
    assert path.name == "plasmidperm.log"
    if sys.platform == "darwin":
        assert "Library/Logs" in str(path)


def test_start_logging_writes_where_it_says(monkeypatch, tmp_path):
    target = tmp_path / "nested" / "plasmidperm.log"
    monkeypatch.setenv("PLASMIDPERM_LOG_FILE", str(target))
    written = gui.start_logging()
    assert written == target
    gui.LOG.info("hello from the test")
    for handler in list(gui.LOG.parent.handlers):
        handler.flush()
        gui.LOG.parent.removeHandler(handler)
        handler.close()
    assert "hello from the test" in target.read_text()


def test_a_free_port_is_returned_unchanged():
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        free = probe.getsockname()[1]
    assert gui.find_free_port("127.0.0.1", free) == free


def test_a_busy_port_is_stepped_around():
    with socket.socket() as taken:
        taken.bind(("127.0.0.1", 0))
        taken.listen(1)
        busy = taken.getsockname()[1]
        chosen = gui.find_free_port("127.0.0.1", busy)
    assert chosen != busy


def test_waiting_gives_up_when_the_server_thread_has_died():
    """A dead server must not keep the user waiting out the whole timeout."""
    started = time.time()
    ready = gui.wait_until_ready("127.0.0.1", 9, timeout=30.0, alive=lambda: False)
    assert ready is False
    assert time.time() - started < 5


def test_waiting_returns_as_soon_as_something_listens():
    with socket.socket() as server:
        server.bind(("127.0.0.1", 0))
        server.listen(1)
        port = server.getsockname()[1]
        assert gui.wait_until_ready("127.0.0.1", port, timeout=5) is True


def test_headless_launch_serves_the_interface(monkeypatch, tmp_path):
    """The installer test starts the app this way, so it has to work."""
    monkeypatch.setenv("PLASMIDPERM_LOG_FILE", str(tmp_path / "plasmidperm.log"))
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]

    result: list[int] = []
    thread = threading.Thread(
        target=lambda: result.append(gui.launch(port=port, headless=True)), daemon=True
    )
    thread.start()
    try:
        assert gui.wait_until_ready("127.0.0.1", port, timeout=30) is True
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/status", timeout=10) as r:
            assert r.status == 200
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=10) as r:
            assert b"PlasmidPerm" in r.read()
    finally:
        import plasmidperm.gui as module

        for handler in list(module.LOG.parent.handlers):
            module.LOG.parent.removeHandler(handler)
            handler.close()


def test_the_native_window_falls_back_when_pywebview_is_missing(monkeypatch):
    monkeypatch.setitem(sys.modules, "webview", None)
    assert gui._show_native_window("http://127.0.0.1:1/") is False
