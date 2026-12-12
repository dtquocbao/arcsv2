"""Copy the installed arcsv package out of the 0.9.7 image. The image stays unchanged."""

import os
import pathlib
import shutil

import arcsv

src = pathlib.Path(arcsv.__file__).resolve().parent
dst = pathlib.Path(os.environ.get("TRACE_DEST", "/trace_work")) / "arcsv"
if dst.exists():
    shutil.rmtree(dst)
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
print(dst)
