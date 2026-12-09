"""Purpose:
    Provide configured paths, table I/O, hashing, checkpoint validation and stage
    logging shared by the gene-diversity scripts.

Usage:
    Imported by 05_prepare_inputs.py, 05_reference_context.py,
    05_calculate_gene_diversity.py and 05_rank_and_recur.py.

Requirements:
    NumPy, pandas; configured broad-diversity/readiness/benchmark/codon directories and
    caller-specific input tables. Call configure(args) before using its functions; importing it does not create output folders.
"""
import os as _hg_os
import sys as _hg_sys
from pathlib import Path as _hg_Path



# Configuration: original database/reference resources and input/output directories.

# Paths are supplied by this script's command-line arguments.
# Upstream mapping/BAM workflow: ../../02_mag_recovery_and_classification/04_global_catalog_and_mapping.sh.

import os

for k in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ[k] = "1"
import csv
import gzip
import json
import hashlib
import time
import sys
import traceback
import resource
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
import pandas as pd










def configure(args):
    """Set paths explicitly before using this module's functions."""
    global _cli, R, V, G, A, B, C
    _cli = args
    R = _hg_Path(_cli.output_dir)
    V = _hg_Path(_cli.population_dir)
    G = _hg_Path(_cli.catalog_run_dir)
    A = _hg_Path(_cli.readiness_dir)
    B = _hg_Path(_cli.benchmark_dir)
    C = _hg_Path(_cli.codon_dir)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def digest(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True).encode()).hexdigest()


def read(p):
    with gzip.open(p, "rt") if str(p).endswith(".gz") else open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def df(p):
    return pd.read_csv(
        p,
        sep="\t",
        keep_default_na=False,
        dtype={
            "partial_status": str,
            "CDS_partial_status": str,
            "gene": str,
            "gene_id": str,
            "gene_key": str,
            "function_id": str,
            "query_id": str,
        },
    )


def path(n):
    p = R / n
    assert p.resolve().is_relative_to(R) and not p.is_symlink()
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def atomic(n, s):
    p = path(n)
    t = path(n + ".tmp")
    t.write_text(s)
    t.replace(p)


def js(n, x):
    atomic(
        n,
        json.dumps(
            x,
            indent=2,
            sort_keys=True,
            default=lambda z: z.item() if isinstance(z, np.generic) else str(z),
        )
        + "\n",
    )


def table(n, rows, fields=None):
    p = path(n)
    t = path(n + ".tmp")
    if isinstance(rows, pd.DataFrame):
        rows.to_csv(
            t,
            sep="\t",
            index=False,
            na_rep="NA",
            compression="gzip" if n.endswith(".gz") else None,
        )
    else:
        rows = list(rows)
        fields = fields or (list(rows[0]) if rows else ["state"])
        with gzip.open(t, "wt") if n.endswith(".gz") else open(t, "w") as f:
            w = csv.DictWriter(
                f, fieldnames=fields, delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            w.writerows(rows)
    t.replace(p)


def record(p):
    p = Path(p)
    s = p.stat()
    return dict(
        path=str(p),
        bytes=s.st_size,
        mtime_ns=s.st_mtime_ns,
        sha256=sha(p),
        hash_status="full",
    )


def log(stage, state, **kw):
    x = dict(
        time=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        pid=os.getpid(),
        stage=stage,
        state=state,
        **kw
    )
    print(json.dumps(x), flush=True)
    with path("logs/events.jsonl").open("a") as f:
        f.write(json.dumps(x) + "\n")
    js("status.json", x)


def signature(files, params=None):
    return digest(dict(inputs={str(p): sha(p) for p in files}, parameters=params))


def cached(name, sig):
    p = path("checkpoints/" + name + ".json")
    if not p.exists():
        return False
    x = json.loads(p.read_text())
    assert x["signature"] == sig, "Incompatible checkpoint " + name
    assert all(sha(R / z["path"]) == z["sha256"] for z in x["outputs"]), (
        "Corrupt checkpoint " + name
    )
    return True


def checkpoint(name, sig, outputs, **kw):
    js(
        "checkpoints/" + name + ".json",
        dict(
            signature=sig,
            outputs=[dict(path=n, sha256=sha(R / n)) for n in outputs],
            **kw
        ),
    )


def execute(stage, fn):
    start = time.time()
    log(stage, "RUNNING")
    try:
        fn()
        log(
            stage,
            "COMPLETED",
            elapsed_seconds=time.time() - start,
            max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )
    except BaseException:
        log(stage, "FAILED", error=traceback.format_exc())
        js("failure.json", dict(stage=stage, error=traceback.format_exc()))
        raise
