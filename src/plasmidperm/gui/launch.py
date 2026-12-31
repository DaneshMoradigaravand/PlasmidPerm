"""``plasmidperm-gui`` -- start the Streamlit interface.

Exists so the GUI can be started with one command from a terminal, from the
macOS application bundle and from Docker, instead of asking the user to find the
app file and run ``streamlit run`` on it by hand.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

APP = Path(__file__).resolve().parent / "app.py"


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    try:
        from streamlit.web import cli as stcli
    except ImportError:
        print(
            "the graphical interface needs Streamlit:\n"
            "    pip install 'plasmidperm[gui]'",
            file=sys.stderr,
        )
        return 1

    # Keep the browser-opening behaviour predictable and stay off telemetry.
    os.environ.setdefault("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")
    # Streamlit executes the app file as a script, so make sure the package is
    # importable even when it is not installed (a checkout, or the macOS
    # bundle's own layout).
    root = str(APP.parents[2])
    os.environ["PYTHONPATH"] = os.pathsep.join(
        [p for p in (root, os.environ.get("PYTHONPATH", "")) if p]
    )
    if root not in sys.path:
        sys.path.insert(0, root)

    # Brand colours, so the bundled app looks the same wherever it is started
    # from and not only inside a checkout that has .streamlit/config.toml.
    theme = [
        "--theme.primaryColor=#0E7490",
        "--theme.backgroundColor=#FFFFFF",
        "--theme.secondaryBackgroundColor=#F1F5F9",
        "--theme.textColor=#0F172A",
    ]
    sys.argv = ["streamlit", "run", str(APP), *theme, *argv]
    return int(stcli.main() or 0)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
