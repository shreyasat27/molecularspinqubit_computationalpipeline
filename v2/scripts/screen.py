"""Kept for old commands: same as `msq screen NAME INPUT [options]` (or `msq plan` with --plan)."""
import sys

from msq.cli import main

args = sys.argv[1:]
plan = "--plan" in args
sys.exit(main(["plan" if plan else "screen", *[a for a in args if a != "--plan"]]))
