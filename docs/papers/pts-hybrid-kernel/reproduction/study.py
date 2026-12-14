"""Paths and checks for the headless release."""
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
BUILD=ROOT/'build/dev-windows-msvc'
WRAPPER=ROOT/'tools/build_dev_windows.cmd'
CLI=BUILD/'sim-cli.exe'
SIGNAL=BUILD/'pts-signal-module.exe'

def check(expr, msg):
    if not expr: raise RuntimeError(msg)
