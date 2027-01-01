"""Starting PlasmidPerm as a desktop application.

The interface is the local web application in :mod:`plasmidperm.server`. This
module turns it into an application: it picks a free port, runs the server on a
background thread, and shows it in a **native window** through ``pywebview`` —
no browser, no URL, nothing for the user to copy and paste. If no window can be
opened it falls back to the browser rather than failing.

A windowed application bundle has nowhere to print to, so anything that goes
wrong before the window appears would otherwise be invisible: the user sees the
icon bounce once and nothing else. Everything here is therefore written to a log
file as well, the server thread's exception is captured rather than swallowed,
and a failure to start raises a dialog that names the log.
"""

from __future__ import annotations

import json
import logging
import os
import socket
import sys
import threading
import time
import webbrowser
from pathlib import Path
from typing import Callable

from plasmidperm import __version__

LOG = logging.getLogger("plasmidperm.gui")
WINDOW_TITLE = f"PlasmidPerm {__version__}"
DEFAULT_PORT = 8731

__all__ = ["launch", "app_main", "log_file"]


def log_file() -> Path:
    """Where the application writes its own log.

    ``PLASMIDPERM_LOG_FILE`` overrides it; otherwise this is the conventional
    place for the platform, so a user can be pointed at it over email.
    """
    override = os.environ.get("PLASMIDPERM_LOG_FILE")
    if override:
        return Path(override).expanduser()
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Logs" / "PlasmidPerm" / "plasmidperm.log"
    if os.name == "nt":
        base = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
        return Path(base) / "PlasmidPerm" / "plasmidperm.log"
    base = os.environ.get("XDG_STATE_HOME") or str(Path.home() / ".local" / "state")
    return Path(base) / "plasmidperm" / "plasmidperm.log"


def start_logging() -> Path | None:
    target = log_file()
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        handler = logging.FileHandler(target, encoding="utf-8")
    except OSError as exc:  # pragma: no cover - unwritable home directory
        LOG.warning("could not open the log file %s: %s", target, exc)
        return None
    handler.setFormatter(
        logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s")
    )
    root = logging.getLogger("plasmidperm")
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    return target


def report_failure(message: str, log_path: Path | None) -> None:
    """Tell the user the application could not start.

    In a terminal that is a line on stderr. A windowed bundle has no terminal,
    so on macOS the same words go into a dialog; the log path is part of the
    message because otherwise there is nothing to go on.
    """
    full = message if log_path is None else f"{message}\n\nThe log is at {log_path}"
    LOG.error(message)
    print(full, file=sys.stderr)
    windowed = getattr(sys, "frozen", False) or os.environ.get("PLASMIDPERM_APP_BUNDLE")
    if sys.platform != "darwin" or not windowed:
        # From a terminal the line above is the report; a dialog would only be
        # in the way.
        return
    try:  # pragma: no cover - needs a macOS window server
        import subprocess

        script = (
            f"display dialog {json.dumps(full)} with title \"PlasmidPerm\" "
            'buttons {"OK"} default button 1 with icon stop'
        )
        subprocess.run(["/usr/bin/osascript", "-e", script], timeout=120, check=False)
    except Exception as exc:  # pragma: no cover - the dialog is a courtesy
        LOG.warning("could not show the failure dialog: %s", exc)


def find_free_port(host: str, preferred: int) -> int:
    """Return ``preferred`` if it is free, else any free port."""
    for candidate in (preferred, 0):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            try:
                sock.bind((host, candidate))
                return int(sock.getsockname()[1])
            except OSError:
                continue
    raise RuntimeError("no free port could be found for the PlasmidPerm interface")


def wait_until_ready(
    host: str,
    port: int,
    timeout: float = 60.0,
    alive: Callable[[], bool] | None = None,
) -> bool:
    """Block until the server accepts connections, or give up.

    ``alive`` is checked between attempts: if the server thread has already
    died, waiting out the timeout only delays the error the user needs to see.
    """
    deadline = time.time() + timeout
    while time.time() < deadline:
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
            sock.settimeout(0.5)
            if sock.connect_ex((host, port)) == 0:
                return True
        if alive is not None and not alive():
            return False
        time.sleep(0.15)
    return False


def launch(
    *,
    host: str = "127.0.0.1",
    port: int = DEFAULT_PORT,
    data_root: str | None = None,
    native: bool = True,
    open_browser: bool = True,
    headless: bool | None = None,
) -> int:
    """Start the interface and block until the window or the server closes."""
    log_path = start_logging()
    if headless is None:
        headless = os.environ.get("PLASMIDPERM_HEADLESS", "").strip() not in (
            "",
            "0",
            "false",
        )
    try:
        import uvicorn
    except ImportError:  # pragma: no cover - depends on the install
        report_failure(
            "The graphical interface needs the 'gui' extra:\n"
            "    pip install 'plasmidperm[gui]'",
            log_path,
        )
        return 2

    from plasmidperm.server.app import create_app

    port = find_free_port(host, port)
    url = f"http://{host}:{port}/"
    app = create_app(data_root=data_root)

    config = uvicorn.Config(
        app, host=host, port=port, log_level="warning", access_log=False
    )
    server = uvicorn.Server(config)
    failure: list[BaseException] = []

    def serve() -> None:
        try:
            server.run()
        except BaseException as exc:  # noqa: BLE001 - re-reported on the main thread
            failure.append(exc)
            LOG.exception("the PlasmidPerm server stopped")

    thread = threading.Thread(target=serve, name="plasmidperm-server", daemon=True)
    thread.start()
    LOG.info("starting the PlasmidPerm server on %s", url)

    if not wait_until_ready(host, port, alive=thread.is_alive):
        reason = (
            f"{type(failure[0]).__name__}: {failure[0]}"
            if failure
            else "it did not respond"
        )
        report_failure(
            f"PlasmidPerm could not start its own service on {url} ({reason}).",
            log_path,
        )
        return 1

    LOG.info("the PlasmidPerm server is answering on %s", url)
    print(f"PlasmidPerm {__version__} is running at {url}")

    if headless:
        # Used by the installer test, which has no window server and needs the
        # process to stay up while it checks that the interface answers.
        try:
            while thread.is_alive():
                thread.join(timeout=0.5)
        except KeyboardInterrupt:
            server.should_exit = True
            thread.join(timeout=5)
        return 0

    window_shown = _show_native_window(url) if native else False
    if not window_shown and open_browser:
        LOG.info("no native window available; falling back to the browser")
        webbrowser.open(url)

    if window_shown:
        # pywebview's event loop has returned, so the user closed the window.
        # Stopping the server is what makes the application quit.
        server.should_exit = True
        thread.join(timeout=5)
        return 0

    try:
        while thread.is_alive():
            thread.join(timeout=0.5)
    except KeyboardInterrupt:
        print("\nstopping PlasmidPerm")
        server.should_exit = True
        thread.join(timeout=5)
    return 0


def _show_native_window(url: str) -> bool:
    """Show the interface in a native window, if ``pywebview`` is available."""
    try:  # pragma: no cover - depends on the install
        import webview
    except ImportError:
        LOG.info("pywebview is not installed")
        return False
    try:  # pragma: no cover - needs a display
        webview.create_window(
            WINDOW_TITLE, url, width=1180, height=880, min_size=(900, 640)
        )
        webview.start()
        return True
    except Exception as exc:
        LOG.warning("falling back to the browser: %s", exc)
        return False


def app_main() -> int:  # pragma: no cover - entry point for the bundled app
    """Entry point for the application bundle and the ``plasmidperm-gui`` command."""
    port = DEFAULT_PORT
    requested = os.environ.get("PLASMIDPERM_PORT", "").strip()
    if requested.isdigit():
        port = int(requested)
    # 127.0.0.1 everywhere except a container, where nothing could reach it.
    host = os.environ.get("PLASMIDPERM_HOST", "").strip() or "127.0.0.1"
    return launch(host=host, port=port)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(app_main())
