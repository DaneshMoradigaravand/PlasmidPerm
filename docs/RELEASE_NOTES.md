PlasmidPerm v2.0.1 — fixes the macOS app failing to start.

### Fixed

**The app would not start once it was dragged to Applications.** `pip` bakes the build-time absolute path of the interpreter into each console script, so the launcher pointed at an interpreter that does not exist on your machine. It exited immediately and the browser opened on a port with nothing behind it (`ERR_CONNECTION_REFUSED`). The launcher now runs the bundled interpreter directly, waits for the server to answer before opening a browser, and reports its log path if it cannot start.

CI tested the bundle in the directory it was built in, which is the one place that bug cannot appear. It now mounts the disk image, copies the app to `/Applications` and runs it from there.

### Note on the Gatekeeper warning

The app is not notarised by Apple yet, so macOS quarantines the download and may call it *damaged*. It is not:

```bash
xattr -cr ~/Downloads/PlasmidPerm-2.0.1-arm64.dmg
```

Then open it, and on first launch right-click the app and choose **Open**. Signing and notarisation are wired into the build and need only an Apple Developer ID; see the [manual](https://github.com/DaneshMoradigaravand/PlasmidPerm/blob/main/docs/MANUAL.md#8-macos-application).

### Everything from v2.0.0

Batch prediction, per-prediction uncertainty, input quality control, the rewritten interface, the manual and worked examples — see the [v2.0.0 notes](https://github.com/DaneshMoradigaravand/PlasmidPerm/releases/tag/v2.0.0) and the [changelog](https://github.com/DaneshMoradigaravand/PlasmidPerm/blob/main/CHANGELOG.md).
