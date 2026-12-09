"""Wait for the paired docking to finish, then run the full analysis.

Why this exists
---------------
The docking is a long serial run and one ligand (L042) takes about ten minutes on its
own because Vina cannot find a clash-free placement and keeps searching. Polling from
a chat loop keeps timing out. This waits properly: it watches the Vina process count
rather than the pose count, so a pose being rewritten mid-file does not look like
completion, and it requires the count to be stable before declaring the run over.

Then it runs analyze_paired.py so the numbers are refreshed without a second step.

Usage:
    python finalize_paired.py [--poll 60]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
POSES = HERE / "work/paired_poses"
TOTAL = 174


def vina_running() -> int:
    """Count vina.exe processes without a shell dependency."""
    try:
        out = subprocess.run(["tasklist", "/FI", "IMAGENAME eq vina.exe"],
                             capture_output=True, text=True, timeout=30).stdout
    except Exception:  # noqa: BLE001
        return 1
    return out.lower().count("vina.exe")


def pose_count() -> int:
    return sum(1 for _ in POSES.rglob("*.pdbqt"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--poll", type=int, default=60)
    args = ap.parse_args()

    last, stable = -1, 0
    while True:
        n = pose_count()
        running = vina_running()
        print(f"[{time.strftime('%H:%M:%S')}] poses {n}/{TOTAL}  vina {running}",
              flush=True)
        if n == last and running == 0:
            stable += 1
        else:
            stable = 0
        last = n
        # two consecutive quiet polls, so a file mid-write is not mistaken for done
        if stable >= 2:
            break
        time.sleep(args.poll)

    print("\n=== docking finished; running the analysis ===", flush=True)
    r = subprocess.run([sys.executable, str(HERE / "scripts/analyze_paired.py")],
                       cwd=HERE)
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())
