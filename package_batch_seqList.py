#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Package batch_seqList-vcurrent as a double-clickable standalone CLI.

Default: build a PyInstaller onedir executable + macOS .command launcher, then zip it.

Usage:
  python package_batch_seqList.py              # build exe + zip
  python package_batch_seqList.py --source     # source-only package (needs Python)
  python package_batch_seqList.py --no-zip
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parent
APP_NAME = "BatchSeqList"

PY_FILES = [
    "batch_seqList-vcurrent.py",
    "RNA_utils_vcurrent.py",
    "emass.py",
    "configpath.py",
]

SCRIPT_FILES = [
    "scripts/spectrum.py",
    "scripts/exceptions.py",
]

CONFIG_FILES = [
    "configfiles/rna_residue.ini",
    "configfiles/dna_residue.ini",
    "configfiles/rna_modification.ini",
    "configfiles/dna_modification.ini",
    "configfiles/prime5_termini.ini",
    "configfiles/prime3_termini.ini",
    "configfiles/element.ini",
    "configfiles/losstype_vcurrent.ini",
    "configfiles/ISOTOPE_new.DAT",
    "configfiles/aa.ini",
]

SOURCE_REQUIREMENTS = """pandas>=2.0
openpyxl>=3.1
numpy>=1.24
"""

SOURCE_README = """# RNA Batch SeqList (source package)

Requires Python 3.10+.

```bash
pip install -r requirements.txt
python batch_seqList-vcurrent.py -i input.xlsx
```
"""

EXE_README = f"""# {APP_NAME} — standalone CLI

No Python install needed.

## macOS (recommended)

Double-click **`{APP_NAME}.command`**

Terminal will open and ask for your Excel path.
You can also drag an `.xlsx` file into the Terminal window when prompted.

## Windows

Double-click **`{APP_NAME}.exe`**

## Advanced (optional)

From Terminal / Command Prompt you can still pass CLI args:

```bash
./{APP_NAME} -i input.xlsx --ion_mode - --instrument both
{APP_NAME}.exe -i input.xlsx --prime5 OH --prime3 P
```

Drag-and-drop an Excel file onto the executable also works.

## Excel format

Required columns: `Name`, `Sequence`  
Optional: `prime5`, `prime3`, `mod`, `ion_mode`, `seq_type`

Output is written to `<excel_dir>/targetList/` by default.
"""


def copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def build_source_package(outdir: Path) -> None:
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True)

    missing = []
    for rel in PY_FILES + SCRIPT_FILES + CONFIG_FILES:
        src = ROOT / rel
        if not src.exists():
            missing.append(rel)
            continue
        copy_file(src, outdir / rel)
    if missing:
        raise FileNotFoundError("Missing required files:\n  " + "\n  ".join(missing))

    (outdir / "scripts" / "__init__.py").write_text("", encoding="utf-8")
    (outdir / "requirements.txt").write_text(SOURCE_REQUIREMENTS, encoding="utf-8")
    (outdir / "README.md").write_text(SOURCE_README, encoding="utf-8")


def _add_data_arg(src: Path, dest_dir: str) -> str:
    sep = ";" if sys.platform.startswith("win") else ":"
    return f"{src}{sep}{dest_dir}"


def build_executable(dist_root: Path) -> Path:
    """Build PyInstaller onedir app into dist_root / APP_NAME."""
    work_dir = ROOT / "build" / "batch_seqList_exe"
    pyi_dist = ROOT / "dist" / APP_NAME
    for path in (work_dir, pyi_dist):
        if path.exists():
            shutil.rmtree(path)

    datas = []
    for rel in CONFIG_FILES:
        src = ROOT / rel
        if not src.exists():
            raise FileNotFoundError(f"Missing config file: {rel}")
        datas.append(_add_data_arg(src, "configfiles"))

    cmd = [
        sys.executable, "-m", "PyInstaller",
        "--noconfirm",
        "--clean",
        "--name", APP_NAME,
        "--onedir",
        "--console",
        "--paths", str(ROOT),
        "--paths", str(ROOT / "scripts"),
        "--distpath", str(ROOT / "dist"),
        "--workpath", str(work_dir),
        "--specpath", str(work_dir),
        # Keep CLI package lean: no GUI / plotting stacks
        "--exclude-module", "PySide6",
        "--exclude-module", "PyQt5",
        "--exclude-module", "PyQt6",
        "--exclude-module", "matplotlib",
        "--exclude-module", "tkinter",
        "--exclude-module", "IPython",
        "--exclude-module", "jupyter",
        "--hidden-import", "openpyxl",
        "--hidden-import", "pandas",
        "--hidden-import", "numpy",
        "--collect-submodules", "openpyxl",
    ]
    for data in datas:
        cmd.extend(["--add-data", data])
    cmd.append(str(ROOT / "batch_seqList-vcurrent.py"))

    print("Running:", " ".join(cmd))
    subprocess.check_call(cmd, cwd=str(ROOT))

    if not pyi_dist.exists():
        raise RuntimeError(f"PyInstaller did not produce {pyi_dist}")

    if dist_root.exists():
        shutil.rmtree(dist_root)
    dist_root.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(pyi_dist, dist_root)

    # macOS double-click launcher (opens Terminal.app)
    if sys.platform == "darwin":
        command_path = dist_root / f"{APP_NAME}.command"
        command_path.write_text(
            "#!/bin/bash\n"
            'cd "$(dirname "$0")"\n'
            f'./{APP_NAME}\n',
            encoding="utf-8",
        )
        command_path.chmod(0o755)
        exe_path = dist_root / APP_NAME
        if exe_path.exists():
            exe_path.chmod(0o755)

    (dist_root / "README.md").write_text(EXE_README, encoding="utf-8")
    return dist_root


def make_zip(outdir: Path, zip_path: Path) -> None:
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(outdir.rglob("*")):
            if not path.is_file():
                continue
            if "__pycache__" in path.parts or path.suffix == ".pyc":
                continue
            zf.write(path, arcname=str(Path(outdir.name) / path.relative_to(outdir)))


def main() -> None:
    parser = argparse.ArgumentParser(description="Package BatchSeqList for distribution")
    parser.add_argument(
        "--source",
        action="store_true",
        help="Build source-only package instead of standalone executable",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory",
    )
    parser.add_argument(
        "--no-zip",
        action="store_true",
        help="Do not create zip archive",
    )
    args = parser.parse_args()

    stamp = datetime.now().strftime("%Y%m%d")
    if args.source:
        outdir = (args.outdir or (ROOT / "dist_batch_seqList_source")).resolve()
        build_source_package(outdir)
        zip_name = f"{outdir.name}_{stamp}.zip"
    else:
        outdir = (args.outdir or (ROOT / f"dist_{APP_NAME}")).resolve()
        build_executable(outdir)
        zip_name = f"{APP_NAME}_standalone_{stamp}.zip"

    print(f"Package built: {outdir}")

    if not args.no_zip:
        zip_path = outdir.parent / zip_name
        make_zip(outdir, zip_path)
        print(f"Zip archive: {zip_path}")


if __name__ == "__main__":
    main()
