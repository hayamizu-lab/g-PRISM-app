# -*- mode: python ; coding: utf-8 -*-
# g-PRISM macOS GUI — PyInstaller spec (onedir + BUNDLE)
#
# Resource path contract (do not break without updating app.py):
#   src/gprism/gui/app.py resolves icons via:
#       Path(__file__).resolve().parent.parent / "resources"
#   i.e. package-relative gprism/resources/ must exist at runtime.
#   Therefore datas MUST place files under destination "gprism/resources"
#   (not "resources" alone). PyInstaller 6 macOS .app symlinks
#   Contents/Frameworks/gprism -> Contents/Resources/gprism so that
#   Path(__file__) under Frameworks/gprism/gui/ resolves correctly.
#
# Build (from repo root, venv active):
#   bash packaging/pyinstaller/build_macos_zip.sh
#   # or: pyinstaller --clean --noconfirm packaging/pyinstaller/g-prism-gui.spec

import importlib.metadata
from pathlib import Path

_repo_root = Path(SPEC).resolve().parent.parent.parent
_version = importlib.metadata.version("g-prism")
_icon = _repo_root / "src/gprism/resources/AppIcon.icns"
_app_icon_png = _repo_root / "src/gprism/resources/app_icon_256.png"
_entry = _repo_root / "src/gprism/gui/app.py"

# Keep aligned with app.py Path(__file__) layout — see header comment above.
_datas = [
    (str(_app_icon_png), "gprism/resources"),
]

_hiddenimports = [
    # GUI plots (FigureCanvasQTAgg)
    "matplotlib.backends.backend_qtagg",
    # Tab export PNG (lazy import in io/export/write_tab2.py)
    "matplotlib.backends.backend_agg",
    # Tab 3 label adjustment (lazy import in plot_tab3_dynamics.py)
    "adjustText",
    # .h5ad load/save (lazy import in io/data_loader.py)
    "anndata",
]

_excludes = [
    # CLI entry points — not bundled in this GUI-only build
    "gprism.cli",
    "scanpy",
    "screcode",
    # Dev / test tooling (reduce bundle size; not needed at runtime)
    "pytest",
    "_pytest",
    "py",
    "pluggy",
    "iniconfig",
    "coverage",
    "hypothesis",
    "IPython",
    "jupyter",
    "jupyter_client",
    "jupyter_core",
    "notebook",
    "ipykernel",
    "ipywidgets",
    "mypy",
    "mypyc",
    "sphinx",
    "docutils",
    "pygments",
    "xmlrunner",
]

a = Analysis(
    [str(_entry)],
    pathex=[str(_repo_root / "src")],
    binaries=[],
    datas=_datas,
    hiddenimports=_hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=_excludes,
    noarchive=False,
    optimize=0,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="g-prism",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon=[str(_icon)],
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="g-prism",
)

app = BUNDLE(
    coll,
    name="g-PRISM.app",
    icon=str(_icon),
    bundle_identifier="org.hayamizu-lab.g-prism",
    version=_version,
)
