"""Run reproducible ngspice cases and reject failed/incomplete simulations."""
from pathlib import Path
import hashlib
import os
import re
import shutil
import subprocess
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = Path(r"C:\FOSSEE\eSim\tools\ngspice\bin\ngspice_con.exe")


def executable(value=None):
    candidate = value or os.environ.get("NGSPICE")
    if not candidate:
        local = list((ROOT / "vendor" / "ngspice47").rglob("ngspice_con.exe"))
        candidate = local[0] if local else shutil.which("ngspice") or DEFAULT
    path = Path(candidate)
    if not path.is_file():
        found = shutil.which(str(candidate))
        if not found:
            raise FileNotFoundError(f"Set NGSPICE to a console ngspice executable: {candidate}")
        path = Path(found)
    return path.resolve()


def version(exe):
    proc = subprocess.run([str(exe), "--version"], capture_output=True, text=True)
    match = re.search(r"ngspice-([\w.]+)", proc.stdout + proc.stderr)
    if proc.returncode or not match:
        raise RuntimeError("Cannot establish simulator version")
    return match.group(1)


def simulate(name, body, control, exe, output, timeout=60):
    directory = Path(output) / "raw" / name
    directory.mkdir(parents=True, exist_ok=True)
    # Avoid accepting a stale data file after a failed run.
    data_path = directory / "data.txt"
    if data_path.exists():
        data_path.unlink()
    deck = "\n".join([
        name, body, ".options reltol=1e-6 abstol=1e-12 vntol=1e-8",
        ".control", "set noaskquit", "set numdgt=12", "set wr_singlescale",
        "set wr_vecnames", control, "quit", ".endc", ".end", ""])
    path = directory / "circuit.cir"
    path.write_text(deck, encoding="ascii")
    env = dict(os.environ, TMP=str(directory.resolve()), TEMP=str(directory.resolve()))
    start = time.perf_counter()
    log_path = directory / 'ngspice.log'
    log_path.write_text('Simulation running\n', encoding='utf-8')
    try:
        proc = subprocess.run([str(exe), "-b", str(path.resolve())], cwd=directory, env=env,
                              capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        def decoded(value):
            return value.decode('utf-8', errors='replace') if isinstance(value, bytes) else value or ''
        log_path.write_text(decoded(error.stdout)+decoded(error.stderr)+f'\nTIMEOUT after {timeout} seconds\n',encoding='utf-8')
        raise RuntimeError(f'{name}: simulator timed out; inspect {log_path}') from error
    elapsed = time.perf_counter() - start
    log = proc.stdout + proc.stderr
    log_path.write_text(log, encoding="utf-8")
    bad = re.search(r"(?im)^\s*(?:error\b|fatal\b)|timestep too small|simulation interrupted|no such vector|unknown parameter", log)
    if proc.returncode or bad or not data_path.exists():
        raise RuntimeError(f"{name}: simulation failed; inspect {directory / 'ngspice.log'}\n{log[-2000:]}")
    data = np.loadtxt(data_path, skiprows=1, ndmin=2)
    if data.size == 0 or not np.all(np.isfinite(data)):
        raise RuntimeError(f"{name}: empty or nonfinite output")
    metadata = dict(name=name, seconds=elapsed,
                    deck_sha256=hashlib.sha256(deck.encode("ascii")).hexdigest(),
                    data_file=str(data_path.relative_to(ROOT)),
                    log_file=str((directory / "ngspice.log").relative_to(ROOT)))
    return data, metadata


def library(name):
    return '.include "' + (ROOT / "models" / name).as_posix() + '"'
