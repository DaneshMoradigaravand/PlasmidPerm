#!/usr/bin/env bash
#
# Build PlasmidPerm.app and a .dmg installer for macOS.
#
# The bundle carries a relocatable CPython, the Python dependencies and the
# model files, so the user installs nothing else. We deliberately do not use
# PyInstaller: Streamlit loads a lot of its own files at run time and freezing
# it is fragile, whereas an embedded interpreter is just a normal install that
# happens to live inside the bundle.
#
# Usage:  ./packaging/macos/build_dmg.sh [version]
# Needs:  macOS, Xcode command line tools, curl. Nothing else.

set -euo pipefail

VERSION="${1:-$(sed -n 's/^version = "\(.*\)"/\1/p' pyproject.toml | head -1)}"
ARCH="$(uname -m)"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BUILD="$ROOT/build/macos"
APP="$BUILD/PlasmidPerm.app"
RES="$APP/Contents/Resources"
DIST="$ROOT/dist"

# A relocatable CPython from the python-build-standalone project.
PY_VERSION="3.12.8"
PY_RELEASE="20241219"
case "$ARCH" in
  arm64) PY_TRIPLE="aarch64-apple-darwin" ;;
  x86_64) PY_TRIPLE="x86_64-apple-darwin" ;;
  *) echo "unsupported architecture: $ARCH" >&2; exit 1 ;;
esac
PY_URL="https://github.com/indygreg/python-build-standalone/releases/download/${PY_RELEASE}/cpython-${PY_VERSION}+${PY_RELEASE}-${PY_TRIPLE}-install_only.tar.gz"

echo "==> building PlasmidPerm $VERSION for $ARCH"
rm -rf "$BUILD"
mkdir -p "$RES" "$APP/Contents/MacOS" "$DIST"

echo "==> fetching the embedded interpreter"
curl -fsSL "$PY_URL" -o "$BUILD/python.tar.gz"
tar -xzf "$BUILD/python.tar.gz" -C "$BUILD"
mv "$BUILD/python" "$RES/python"
rm "$BUILD/python.tar.gz"

PY="$RES/python/bin/python3"
echo "==> installing PlasmidPerm and its dependencies"
"$PY" -m pip install --upgrade pip --quiet
"$PY" -m pip install --quiet "$ROOT[gui]"

echo "==> copying the model files"
cp -R "$ROOT/Metadata" "$RES/Metadata"
cp -R "$ROOT/examples" "$RES/examples"
cp "$ROOT/docs/MANUAL.md" "$RES/MANUAL.md"

echo "==> trimming the bundle"
find "$RES/python" -name "__pycache__" -type d -prune -exec rm -rf {} + 2>/dev/null || true
find "$RES/python" -name "*.pyc" -delete 2>/dev/null || true
rm -rf "$RES/python/lib/python3.12/test" "$RES/python/lib/python3.12/idlelib" \
       "$RES/python/lib/python3.12/tkinter" 2>/dev/null || true

echo "==> making the entry points relocatable"
# pip bakes the build-time absolute path into each console script's shebang, so
# the scripts stop working the moment the bundle is moved -- which is always,
# because the user drags it to /Applications. Replace them with shell wrappers
# that resolve the interpreter next to themselves.
for name in plasmidperm:plasmidperm.cli plasmidperm-gui:plasmidperm.gui.launch; do
  script="${name%%:*}"
  module="${name##*:}"
  cat > "$RES/python/bin/$script" <<WRAPPER
#!/bin/sh
DIR="\$(cd "\$(dirname "\$0")" && pwd)"
export PLASMIDPERM_DATA="\${PLASMIDPERM_DATA:-\$DIR/../../Metadata}"
exec "\$DIR/python3" -m $module "\$@"
WRAPPER
  chmod +x "$RES/python/bin/$script"
done

echo "==> writing the launcher"
cat > "$APP/Contents/MacOS/PlasmidPerm" <<'LAUNCHER'
#!/bin/bash
# Starts the PlasmidPerm interface and opens it in the default browser.
set -e
HERE="$(cd "$(dirname "$0")/../Resources" && pwd)"
export PLASMIDPERM_DATA="$HERE/Metadata"
export STREAMLIT_BROWSER_GATHER_USAGE_STATS=false
export STREAMLIT_SERVER_HEADLESS=true
export STREAMLIT_GLOBAL_DEVELOPMENT_MODE=false

LOG="$HOME/Library/Logs/PlasmidPerm.log"
mkdir -p "$(dirname "$LOG")"

PORT=8501
while lsof -i :$PORT >/dev/null 2>&1 && [ $PORT -lt 8520 ]; do PORT=$((PORT + 1)); done

echo "--- $(date): starting on port $PORT" >>"$LOG"

# Call the interpreter directly rather than a console script: the interpreter
# is a real binary inside the bundle, so it works wherever the app is moved.
"$HERE/python/bin/python3" -m plasmidperm.gui.launch \
    --server.port "$PORT" >>"$LOG" 2>&1 &
SERVER=$!
trap 'kill $SERVER 2>/dev/null || true' EXIT

READY=0
for _ in $(seq 1 120); do
  if curl -fs "http://localhost:$PORT" >/dev/null 2>&1; then READY=1; break; fi
  if ! kill -0 $SERVER 2>/dev/null; then break; fi
  sleep 0.5
done

if [ "$READY" != "1" ]; then
  # Tell the user instead of opening a browser on a port with nothing behind it.
  osascript -e "display alert \"PlasmidPerm could not start\" message \"The log is at $LOG\"" >/dev/null 2>&1 || true
  tail -40 "$LOG" >&2 || true
  exit 1
fi

open "http://localhost:$PORT"
wait $SERVER
LAUNCHER
chmod +x "$APP/Contents/MacOS/PlasmidPerm"

echo "==> writing Info.plist"
cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>PlasmidPerm</string>
  <key>CFBundleDisplayName</key><string>PlasmidPerm</string>
  <key>CFBundleIdentifier</key><string>sa.edu.kaust.ide.plasmidperm</string>
  <key>CFBundleVersion</key><string>$VERSION</string>
  <key>CFBundleShortVersionString</key><string>$VERSION</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleExecutable</key><string>PlasmidPerm</string>
  <key>CFBundleIconFile</key><string>PlasmidPerm</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>NSHighResolutionCapable</key><true/>
  <key>LSApplicationCategoryType</key><string>public.app-category.education</string>
  <key>NSHumanReadableCopyright</key><string>MIT licence. Moradigaravand lab, KAUST.</string>
</dict></plist>
PLIST

echo "==> building the icon"
ICONSET="$BUILD/PlasmidPerm.iconset"
mkdir -p "$ICONSET"
for size in 16 32 64 128 256 512; do
  sips -z $size $size "$ROOT/assets/icon_1024.png" \
       --out "$ICONSET/icon_${size}x${size}.png" >/dev/null
  double=$((size * 2))
  sips -z $double $double "$ROOT/assets/icon_1024.png" \
       --out "$ICONSET/icon_${size}x${size}@2x.png" >/dev/null
done
iconutil -c icns "$ICONSET" -o "$RES/PlasmidPerm.icns"

IDENTITY="${CODESIGN_IDENTITY:--}"
ENTITLEMENTS="$ROOT/packaging/macos/entitlements.plist"

if [ "$IDENTITY" = "-" ]; then
  echo "==> signing (ad-hoc)"
  # Enough to launch locally, but macOS still quarantines the download and
  # reports it as "damaged" until the user clears the attribute by hand.
  codesign --force --deep --sign - "$APP"
else
  echo "==> signing with $IDENTITY"
  # Nested code must be signed before the bundle that contains it, so walk the
  # Mach-O files depth first and sign the .app last. --deep is not a substitute:
  # it skips files it does not recognise as code.
  find "$RES" \( -name "*.dylib" -o -name "*.so" -o -perm +111 -type f \) -print0 |
    while IFS= read -r -d "" file; do
      if file "$file" | grep -q "Mach-O"; then
        codesign --force --timestamp --options runtime \
                 --entitlements "$ENTITLEMENTS" --sign "$IDENTITY" "$file" \
                 >/dev/null 2>&1 || true
      fi
    done
  codesign --force --timestamp --options runtime \
           --entitlements "$ENTITLEMENTS" --sign "$IDENTITY" \
           "$APP/Contents/MacOS/PlasmidPerm"
  codesign --force --timestamp --options runtime \
           --entitlements "$ENTITLEMENTS" --sign "$IDENTITY" "$APP"
  codesign --verify --deep --strict --verbose=2 "$APP"
fi

echo "==> building the disk image"
DMG="$DIST/PlasmidPerm-${VERSION}-${ARCH}.dmg"
rm -f "$DMG"
STAGE="$BUILD/dmg"
mkdir -p "$STAGE"
cp -R "$APP" "$STAGE/"
ln -s /Applications "$STAGE/Applications"
cp "$ROOT/docs/MANUAL.md" "$STAGE/Manual.md"
hdiutil create -volname "PlasmidPerm $VERSION" -srcfolder "$STAGE" \
        -ov -format UDZO "$DMG" >/dev/null

if [ "$IDENTITY" != "-" ]; then
  codesign --force --timestamp --sign "$IDENTITY" "$DMG"
fi

# Notarisation: Apple scans the disk image and issues a ticket, which stapler
# attaches to it. Without this, every download is quarantined and macOS claims
# the file is damaged. Needs an Apple Developer Program membership.
if [ -n "${NOTARIZE_PROFILE:-}" ]; then
  echo "==> notarising (this usually takes a few minutes)"
  KEYCHAIN_ARG=""
  [ -n "${NOTARIZE_KEYCHAIN:-}" ] && KEYCHAIN_ARG="--keychain $NOTARIZE_KEYCHAIN"
  # shellcheck disable=SC2086
  xcrun notarytool submit "$DMG" --keychain-profile "$NOTARIZE_PROFILE" \
        $KEYCHAIN_ARG --wait
  xcrun stapler staple "$DMG"
  xcrun stapler validate "$DMG"
  spctl --assess --type open --context context:primary-signature -vv "$DMG" || true
fi

echo
echo "built $DMG"
du -h "$DMG" | cut -f1
