#!/usr/bin/env bash
# Reproducible macOS (Apple Silicon) standalone GUI build and zip.
#
# Usage (from the repository root, with the project virtual environment active):
#   bash packaging/pyinstaller/build_macos_zip.sh
#
# Output:
#   dist/g-PRISM.app
#   dist/g-PRISM-<version>-macos-<arch>/
#   dist/g-PRISM-<version>-macos-<arch>.zip

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_ROOT"

APP="$REPO_ROOT/dist/g-PRISM.app"
BIN="$APP/Contents/MacOS/g-prism"
LAUNCH_SECS="${LAUNCH_SECS:-5}"
MAX_APP_MB="${MAX_APP_MB:-1024}"
SPEC_PATH="packaging/pyinstaller/g-prism-gui.spec"

echo "== g-PRISM macOS standalone build =="
echo "REPO_ROOT: $REPO_ROOT"

# ---------------------------------------------------------------------------
# 1. Confirm gprism is loaded from this repository (not another checkout).
# ---------------------------------------------------------------------------
python - <<PY
from pathlib import Path
import gprism

expected = Path("$REPO_ROOT").resolve() / "src" / "gprism"
actual = Path(gprism.__file__).resolve().parent
if actual != expected:
    raise SystemExit(
        f"FAIL: gprism is loaded from {actual}, expected {expected}. "
        "Run 'pip install -e .' from this repository before building."
    )
print(f"OK: gprism loaded from {actual}")
PY

# ---------------------------------------------------------------------------
# 2. PyInstaller build
# ---------------------------------------------------------------------------
pyinstaller --clean --noconfirm "$SPEC_PATH"

# ---------------------------------------------------------------------------
# 3. Smoke checks on dist/g-PRISM.app
# ---------------------------------------------------------------------------
echo "== smoke checks =="
test -d "$APP" || { echo "FAIL: .app not found: $APP"; exit 1; }
test -x "$BIN" || { echo "FAIL: executable missing or not executable: $BIN"; exit 1; }
echo "OK: executable present at $BIN"

ICON=""
if [[ -f "$APP/Contents/Resources/gprism/resources/app_icon_256.png" ]]; then
  ICON="$APP/Contents/Resources/gprism/resources/app_icon_256.png"
else
  ICON="$(find "$APP/Contents" -name app_icon_256.png -print -quit 2>/dev/null || true)"
fi
test -n "$ICON" && test -f "$ICON" || { echo "FAIL: app_icon_256.png not found in bundle"; exit 1; }
echo "OK: app icon bundled at $ICON"

FONT=""
if [[ -f "$APP/Contents/Resources/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf" ]]; then
  FONT="$APP/Contents/Resources/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf"
else
  FONT="$(find "$APP/Contents" -name DejaVuSans.ttf -print -quit 2>/dev/null || true)"
fi
test -n "$FONT" && test -f "$FONT" || { echo "FAIL: DejaVuSans.ttf not found in bundle"; exit 1; }
echo "OK: Tab 3 footer font bundled at $FONT"

FORBIDDEN_TOP=(
  "Contents/Resources/data"
  "Contents/Resources/tutorials"
  "Contents/Resources/images"
  "Contents/Resources/.git"
  "Contents/Resources/.venv"
  "Contents/Resources/venv"
  "Contents/Resources/venv_gprism"
)
for rel in "${FORBIDDEN_TOP[@]}"; do
  if [[ -e "$APP/$rel" ]]; then
    echo "FAIL: forbidden path bundled: $rel"
    exit 1
  fi
done

FORBIDDEN_ANYWHERE=(.git .venv venv venv_gprism)
for name in "${FORBIDDEN_ANYWHERE[@]}"; do
  if find "$APP" -name "$name" -type d -print -quit 2>/dev/null | grep -q .; then
    echo "FAIL: forbidden directory '$name' found inside bundle"
    find "$APP" -name "$name" -type d 2>/dev/null | head -5
    exit 1
  fi
done
echo "OK: no forbidden repository directories in bundle"

if find "$APP" -iname '*classify_method_a*' -print -quit 2>/dev/null | grep -q .; then
  echo "FAIL: deleted module classify_method_a found inside bundle"
  find "$APP" -iname '*classify_method_a*' 2>/dev/null | head -5
  exit 1
fi
echo "OK: classify_method_a not present in bundle"

APP_KB=$(du -sk "$APP" | awk '{print $1}')
APP_MB=$((APP_KB / 1024))
echo "Size: ${APP_MB} MB (.app)"
if (( APP_MB > MAX_APP_MB )); then
  echo "FAIL: .app exceeds ${MAX_APP_MB} MB — inspect bundle contents"
  find "$APP" -type f -exec du -k {} + 2>/dev/null | sort -rn | head -15
  exit 1
fi
echo "OK: size within ${MAX_APP_MB} MB limit"

echo "Launching for ${LAUNCH_SECS}s..."
"$BIN" &
PID=$!
sleep "$LAUNCH_SECS"
if kill -0 "$PID" 2>/dev/null; then
  kill "$PID" 2>/dev/null || true
  wait "$PID" 2>/dev/null || true
  echo "OK: process survived ${LAUNCH_SECS}s"
else
  echo "FAIL: process exited before ${LAUNCH_SECS}s (check terminal stderr above)"
  exit 1
fi

# ---------------------------------------------------------------------------
# 4. Assemble the distribution folder and zip with ditto --norsrc
#    (preserves .app symlinks without bundling local extended attributes / ._* files).
# ---------------------------------------------------------------------------
VERSION="$(python -c 'import importlib.metadata as m; print(m.version("g-prism"))')"
ARCH="$(uname -m)"
STAGE_NAME="g-PRISM-${VERSION}-macos-${ARCH}"
STAGE="$REPO_ROOT/dist/${STAGE_NAME}"
ZIP="$REPO_ROOT/dist/${STAGE_NAME}.zip"

rm -rf "$STAGE"
mkdir -p "$STAGE/LICENSES"
ditto --norsrc "$APP" "$STAGE/g-PRISM.app"
cp "$REPO_ROOT/packaging/pyinstaller/THIRD_PARTY_LICENSES.txt" "$STAGE/THIRD_PARTY_LICENSES.txt"
cp "$REPO_ROOT/LICENSE" "$STAGE/LICENSES/LICENSE-MIT.txt"
cp "$REPO_ROOT/packaging/pyinstaller/licenses/LICENSE-LGPL-3.0.txt" "$STAGE/LICENSES/LICENSE-LGPL-3.0.txt"
cp "$REPO_ROOT/packaging/pyinstaller/licenses/LICENSE-GPL-3.0.txt" "$STAGE/LICENSES/LICENSE-GPL-3.0.txt"

codesign --verify --deep --strict "$STAGE/g-PRISM.app"
echo "OK: code signature valid on staged g-PRISM.app"

rm -f "$ZIP"
ditto -c -k --norsrc --keepParent "$STAGE" "$ZIP"

if unzip -Z1 "$ZIP" | grep -qE '(^|/)\._|__MACOSX'; then
  echo "FAIL: AppleDouble metadata (._* / __MACOSX) leaked into $ZIP"
  exit 1
fi
echo "OK: zip archive contains no AppleDouble metadata"

echo "== build complete =="
echo "APP: $APP (${APP_MB} MB)"
echo "ZIP: $ZIP ($(du -sh "$ZIP" | awk '{print $1}'))"
echo "STAGE: $STAGE"
ls -la "$STAGE" "$STAGE/LICENSES"
