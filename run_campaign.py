"""Wulver entry point: run rows of a parameter table and write one result row per (table row, command).

    python run_campaign.py TABLE.csv --out DIR --rows 0:50              # table rows 0..49
    python run_campaign.py TABLE.csv --out DIR --chunk 50 --task 3      # rows 150..199 (task defaults to $SLURM_ARRAY_TASK_ID)

TABLE is CSV (header row) or JSON (list of objects).  Columns: any ``model.Params`` field (``p_`` prefix allowed; missing or blank =
default; placement ``none`` = no neuron keeps w), plus optional ``command`` (AVA | AVB | both; default both), ``ic`` (default rest) and ``ic_seed`` (default 0).
Other columns must be ``id`` or ``x_*`` (copied to the output row); anything else is an error (typo guard).  ``--config`` is a ScoreConfig JSON (default ScoreConfig()).
Output: DIR/rows_<start>_<stop>.csv, one line per run (flushed as it finishes), columns = table_row, extras, score.ROW_COLUMNS,
config_json.  BLAS is pinned to one thread before numpy loads.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
from dataclasses import fields  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import model  # noqa: E402
import score  # noqa: E402
from metrics import ScoreConfig, config_from_dict  # noqa: E402

PARAM_NAMES = {f.name for f in fields(model.Params)}
RUN_KEYS = {"command", "ic", "ic_seed"}


def read_table(path):
    path = Path(path)
    if path.suffix == ".json":
        return json.loads(path.read_text())
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def rows_to_run(table_len, rows, chunk, task):
    if rows:
        a, _, b = rows.partition(":")
        return int(a or 0), min(int(b), table_len) if b else table_len
    if chunk:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)) if task is None else task
        return task * chunk, min((task + 1) * chunk, table_len)
    return 0, table_len


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rows", help="START:STOP (STOP exclusive)")
    ap.add_argument("--chunk", type=int, help="rows per array task")
    ap.add_argument("--task", type=int, help="array task id (default $SLURM_ARRAY_TASK_ID, else 0)")
    ap.add_argument("--config", help="ScoreConfig JSON file")
    a = ap.parse_args(argv)

    table = read_table(a.table)
    config = config_from_dict(json.loads(Path(a.config).read_text())) if a.config else ScoreConfig()
    start, stop = rows_to_run(len(table), a.rows, a.chunk, a.task)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"rows_{start}_{stop}.csv"
    columns = None
    with open(path, "w", newline="") as fh:
        for i in range(start, stop):
            row = {k.removeprefix("p_"): v for k, v in table[i].items() if v not in ("", None)}  # blank cell = default
            extras = {k: row.pop(k) for k in [k for k in row if k == "id" or k.startswith("x_")]}
            unknown = set(row) - PARAM_NAMES - RUN_KEYS
            if unknown:
                sys.exit(f"table row {i}: unknown columns {sorted(unknown)} (extras must be 'id' or 'x_*')")
            params = model.params_from_dict(row)
            cmd = str(row.get("command", "both")).strip()
            commands = model.COMMANDS if cmd in ("both", "") else (cmd,)
            for command in commands:
                rec = score.score(params, command, ic=row.get("ic") or "rest", ic_seed=int(float(row.get("ic_seed") or 0)),
                                  config=config)
                rec = {"table_row": i, **extras, **rec}
                if columns is None:
                    columns = list(rec)
                    w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
                    w.writeheader()
                w.writerow(rec)
                fh.flush()
                print(f"row {i} {command}: {rec['status']} P/A {rec['pa_cycles']:.4f} f {rec['frequency_hz']:.4f} "
                      f"{rec['classification']} ({rec['wall_time_s']:.1f} s)", flush=True)
    print("wrote", path)


if __name__ == "__main__":
    main()
