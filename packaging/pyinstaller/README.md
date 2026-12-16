# Standalone macOS App Build

This directory holds the PyInstaller configuration used to build the
unsigned macOS (Apple Silicon) desktop GUI, `g-PRISM.app`, and the
license notices that must ship with it.

The standalone app is **GUI-only**. Command-line tools (`g-prism-batch`,
`g-prism-qc-recode-10x`) and example datasets are not bundled; users who
need those should install g-PRISM from source (see the repository
`README.md`).

Build artifacts (`build/`, `dist/`, `*.zip`) are not committed.

## Requirements

- macOS on Apple Silicon (`arm64`)
- The project virtual environment with g-PRISM installed in editable
  mode from **this** repository (`pip install -e .`)
- PyInstaller installed in that environment (`pip install pyinstaller`).
  PyInstaller is a build-time tool and is not a runtime dependency of
  g-PRISM.

## Build

From the repository root in macOS `Terminal.app`, with the virtual
environment active:

```bash
pip install -e .
pip install pyinstaller
bash packaging/pyinstaller/build_macos_zip.sh
```

The script:

1. Checks that the `gprism` package is loaded from this repository.
2. Runs `pyinstaller --clean --noconfirm packaging/pyinstaller/g-prism-gui.spec`.
3. Verifies `dist/g-PRISM.app` (executable, window icon, Tab 3 footer
   font, absence of sample data / deleted modules, size, and a 5-second
   launch that does not crash).
4. Assembles `dist/g-PRISM-<version>-macos-<arch>/` with `g-PRISM.app`,
   `THIRD_PARTY_LICENSES.txt`, and `LICENSES/`, verifies the bundle
   signature, and compresses it with `ditto -c -k --norsrc --keepParent`
   so symbolic links inside `.app` are preserved without leaking local
   extended attributes (`._*` files).

Output:

- `dist/g-PRISM.app`
- `dist/g-PRISM-0.1.0-macos-arm64.zip` (version and architecture are
  taken from the installed package and `uname -m`)

## GitHub Releases description template

Paste and adapt the following when publishing a GitHub Release.

```markdown
Initial public release of **g-PRISM** (*Gene expression dynamics modeling along the PRIncipal trajectory of Stem cell Maturation*).

### Standalone macOS App (Apple Silicon)

- **`g-PRISM-0.1.0-macos-arm64.zip`** — Standalone desktop GUI (`g-PRISM.app`). Python is not required on the target Mac.

Unzip the archive. It contains:

- `g-PRISM.app` — the desktop GUI application
- `THIRD_PARTY_LICENSES.txt` — MIT / LGPL third-party notices
- `LICENSES/` — MIT, GNU LGPL v3, and GNU GPL v3 license texts

### System Requirements

- macOS on Apple Silicon (`arm64`)

### First Launch on macOS

Because this build is not Apple-notarized, macOS blocks the very first launch by default. Approve it once using the standard macOS settings:

1. Double-click `g-PRISM.app` in Finder, and click **Done** when the warning dialog appears.
2. Open **System Settings → Privacy & Security**, scroll down to the **Security** section, and click **Open Anyway** next to `"g-PRISM" was blocked` (then confirm with Touch ID or your password; on older macOS versions, right-click `g-PRISM.app` → **Open**).

From the second launch onward, `g-PRISM.app` opens normally by double-clicking. (Initial startup may take ~10 seconds while macOS verifies bundled libraries.)

### Sample Data & Command-Line Tools

- **Example datasets** are not bundled inside the `.zip`. Obtain them from this repository (`data/hPSC-LV-CM/` and `data/toy_scrnaseq/`) or from GEO (**GSE203375**), and load them via **Browse** in the GUI.
- **Command-line tools** (`g-prism-batch` and `g-prism-qc-recode-10x`) are not included in the standalone app. To use the CLI, install g-PRISM from source as described in the repository `README.md`.
```
