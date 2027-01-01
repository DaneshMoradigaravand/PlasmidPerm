PlasmidPerm v2.1.0 — PlasmidPerm is now a standalone desktop application.

## What changed

The interface used to be a Streamlit app that opened in your browser. It is now
a **real application in its own window**: no browser, no URL, no account, and
no internet connection. The window is served by a small local service bound to
`127.0.0.1` that starts and stops with it, and everything — Python, the
libraries, the window toolkit and the models — is inside the app bundle.

Behind the window is a documented local API (`/api/status`, `/api/qc`,
`/api/predict`, `/api/report`), which runs exactly the code the command line
runs, so the two can never drift apart.

The predictions themselves are unchanged.

## Install on macOS

Download the disk image for your Mac — `PlasmidPerm-2.1.0-arm64.dmg` for Apple
silicon, `PlasmidPerm-2.1.0-x86_64.dmg` for Intel — then, **required**, clear
the quarantine flag macOS puts on anything it has not seen notarised:

```bash
xattr -cr ~/Downloads/PlasmidPerm-2.1.0-arm64.dmg
```

Open the image, drag **PlasmidPerm** to Applications, and on first launch
right-click it and choose **Open**.

## Install with pip

```bash
pip install "plasmidperm[desktop]"   # the application
plasmidperm-gui
```

`[gui]` installs the same interface without the window toolkit; it then opens
in your browser instead.
