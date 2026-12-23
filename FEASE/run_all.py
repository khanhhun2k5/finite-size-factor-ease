import os
import subprocess
import sys
import time
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "src"

EXPERIMENTS = ("e4_real_factor", "e1_collapse", "e3_direction", "e2_heterogeneous", "e5_common_volatility",
               "e6_direction_power", "e7_sector", "e8_dimension")


def main(names):
    for name in names:
        start = time.perf_counter()
        subprocess.run([sys.executable, "-m", f"experiments.{name}"], check=True, cwd=SOURCE,
                       env={**os.environ, "PYTHONPATH": str(SOURCE)})
        print(f"{name}: {time.perf_counter() - start:.0f}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or (*EXPERIMENTS, "figures"))
