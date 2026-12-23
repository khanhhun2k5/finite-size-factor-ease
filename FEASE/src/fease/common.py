import hashlib
import inspect
import json
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed
from joblib import hash as content_hash

ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "data" / "processed"
SMOKE = "--smoke" in sys.argv
RESULTS = ROOT / "report" / "table" if not SMOKE else Path.home() / ".cache" / "fease" / "smoke"
FIGURES = ROOT / "report" / "figure"
CHECKPOINTS = Path(os.environ.get("FEASE_CHECKPOINTS", Path.home() / ".cache" / "fease"))
CHECKPOINT_PARTS = 25
MINIMUM_PART = 12
NUMERICAL_MODULES = ("common.py", "kernels.py", "limit.py")
WORKERS = int(os.environ.get("FEASE_WORKERS", max(1, (os.cpu_count() or 2) - 2)))
BLOCK = 20


def tail_count(n, exponent=0.35):
    return int(np.floor(n ** exponent))


def generator(seed, *keys):
    return np.random.default_rng(np.random.SeedSequence([seed, *keys]))


def student(rng, df, size):
    return rng.standard_t(df, size)


def checkpoint_folder(function, tasks):
    digest = hashlib.sha256()
    package = Path(__file__).parent
    for path in [package / name for name in NUMERICAL_MODULES] + [Path(inspect.getfile(function))]:
        digest.update(path.read_bytes())
    digest.update(content_hash(tasks).encode())
    return CHECKPOINTS / f"{function.__name__}_{digest.hexdigest()[:20]}"


def run_parallel(function, tasks, workers=WORKERS):
    folder = checkpoint_folder(function, tasks)
    folder.mkdir(parents=True, exist_ok=True)
    step = max(MINIMUM_PART, -(-len(tasks) // CHECKPOINT_PARTS))
    results = []
    with Parallel(n_jobs=workers, batch_size="auto") as pool:
        for start in range(0, len(tasks), step):
            path = folder / f"{start:07d}.pkl"
            if path.exists():
                results += pickle.loads(path.read_bytes())
                continue
            part = pool(delayed(function)(*task) for task in tasks[start:start + step])
            temporary = path.with_suffix(".tmp")
            temporary.write_bytes(pickle.dumps(part))
            temporary.replace(path)
            results += part
            print(f"{time.strftime('%H:%M:%S')} {function.__name__} {len(results)}/{len(tasks)}", flush=True)
    if len(results) != len(tasks):
        raise RuntimeError(f"Expected {len(tasks)} results, found {len(results)} in {folder}")
    return results


def percentile_interval(samples, level=0.95, axis=0):
    tail = (1 - level) / 2
    return np.quantile(samples, tail, axis=axis), np.quantile(samples, 1 - tail, axis=axis)


def save_table(frame, name):
    RESULTS.mkdir(parents=True, exist_ok=True)
    frame.to_csv(RESULTS / f"{name}.csv", index=False, encoding="utf-8")


def save_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=float), encoding="utf-8")


def save_summary(name, payload):
    save_json(RESULTS / f"{name}.json", payload)


class Timer:
    def __enter__(self):
        self.start = time.perf_counter()
        return self

    def __exit__(self, *_):
        self.seconds = time.perf_counter() - self.start
