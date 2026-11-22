#!/usr/bin/env python3
"""Run the five exact calculations in Appendix B of Mac_V6.2, in manuscript order."""
from pathlib import Path
import subprocess
import sys

CHECKS = (
    "check_boundary_rows.py",
    "check_rankfour.py",
    "check_quadratic.py",
    "check_cubic.py",
    "check_height.py",
)


def main():
    directory = Path(__file__).resolve().parent
    for check in CHECKS:
        print(f"== {check} ==", flush=True)
        subprocess.run([sys.executable, str(directory / check)], check=True)
    print(f"All {len(CHECKS)} exact checks passed.")


if __name__ == "__main__":
    main()
