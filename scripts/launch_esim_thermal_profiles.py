"""Launch installed eSim with project thermal profiles; no installed source edits."""
from pathlib import Path
import argparse
import os
import runpy
import sys

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--esim-root", type=Path, default=Path(r"C:\FOSSEE\eSim"))
args = parser.parse_args()
source = args.esim_root / "src"
if not (source / "frontEnd/Application.py").is_file():
    parser.error("eSim Application.py was not found")
sys.path[:0] = [str(ROOT), str(source), str(source / "frontEnd")]
os.environ.setdefault("ESIM_ENV_READY", "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
from esim_extension.electrothermal_controls import install
from kicadtoNgspice.KicadtoNgspice import MainWindow
install(MainWindow)
sys.argv = [str(source / "frontEnd/Application.py")]
runpy.run_path(sys.argv[0], run_name="__main__")
