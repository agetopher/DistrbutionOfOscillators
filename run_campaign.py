"""Wulver entry point: run rows of a parameter table and write one result row per (table row, command).

    python run_campaign.py TABLE.csv --out DIR --rows 0:50              # table rows 0..49
    python run_campaign.py TABLE.csv --out DIR --chunk 50 --task 3      # rows 150..199 (task defaults to $SLURM_ARRAY_TASK_ID)

TABLE is CSV (header row) or JSON (list of objects).  Columns: any ``model.Params`` field (``p_`` prefix allowed; missing or blank =
default; placement ``none`` = no neuron keeps w), plus optional ``command`` (AVA | AVB | both; default both), ``ic`` (default rest)
and ``ic_seed`` (default 0).  Other columns must be ``id`` or ``x_*`` (copied to the output row); anything else is an error.
``--config`` is a ScoreConfig JSON (default ScoreConfig()).

Safety:
  * The WHOLE table is validated before any row runs (unknown columns, non-numeric cells, bad ic / ic_seed / command, duplicate
    gap keys); any error is listed and the program exits with status 2 without writing anything.
  * Never overwrites: output goes to DIR/rows_<start>_<stop>.csv.partial and is renamed to DIR/rows_<start>_<stop>.csv when the
    chunk is complete.  If either name already exists the program refuses (status 1); delete the stale file to rerun the chunk.
  * A row that fails while running becomes a row with status 'exception' / 'invalid_params' and an error text; the chunk goes on.
  * Row ranges: negative indices are rejected (status 2); a range that starts past the end of the table (a surplus array task)
    exits with status 0 and writes no file.
Output columns: table_row, extras, score.ROW_COLUMNS, config_json.  BLAS is pinned to one thread before numpy loads.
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


def split_row(raw):
    """(params_dict, extras, run) from a raw table row; blank cells are dropped.  Raises ValueError on a bad cell/column."""
    row = {k.removeprefix("p_") if k.startswith("p_") else k: v for k, v in raw.items() if v not in ("", None)}
    extras = {k: row.pop(k) for k in [k for k in row if k == "id" or k.startswith("x_")]}
    run = {k: row.pop(k) for k in [k for k in row if k in RUN_KEYS]}
    unknown = sorted(set(row) - PARAM_NAMES)
    if unknown:
        raise ValueError(f"unknown column(s) {unknown} (extras must be 'id' or 'x_*')" + ("; beta was renamed g_w" if "beta" in unknown else ""))
    params = model.params_from_dict(row)  # non-numeric cells, bad bool, duplicate gap keys raise ValueError
    command = str(run.get("command", "both")).strip()
    if command not in ("both", *model.COMMANDS):
        raise ValueError(f"command {command!r} must be AVA, AVB or both")
    seed = float(run.get("ic_seed", 0))
    if seed != int(seed) or seed < 0:
        raise ValueError(f"ic_seed {run.get('ic_seed')!r} must be a non-negative integer")
    model.parse_ic(run.get("ic", "rest"), int(seed))
    return params, extras, {"commands": model.COMMANDS if command == "both" else (command,), "ic": run.get("ic", "rest"), "ic_seed": int(seed)}


def row_range(n, rows, chunk, task):
    """(start, stop) from --rows or --chunk/--task; ValueError for negative or malformed values."""
    if rows:
        a, _, b = rows.partition(":")
        start, stop = int(a or 0), (int(b) if b else n)
    elif chunk:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)) if task is None else task
        if chunk < 1:
            raise ValueError("--chunk must be >= 1")
        start, stop = task * chunk, (task + 1) * chunk
    else:
        start, stop = 0, n
    if start < 0 or stop < 0:
        raise ValueError(f"negative row index in range {start}:{stop}")
    return start, min(stop, n)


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
    try:
        start, stop = row_range(len(table), a.rows, a.chunk, a.task)
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    errors, parsed = [], {}
    for i, raw in enumerate(table):  # whole table, whatever the range
        try:
            parsed[i] = split_row(raw)
        except (ValueError, TypeError, AttributeError) as exc:
            errors.append(f"table row {i}: {exc}")
    if errors:
        print("\n".join(errors[:50]) + (f"\n... {len(errors)} errors in total" if len(errors) > 50 else ""), file=sys.stderr)
        sys.exit(2)
    if start >= stop:
        print(f"rows {start}:{stop} are outside the table ({len(table)} rows); nothing to do")
        return
    out = Path(a.out)
    final = out / f"rows_{start}_{stop}.csv"
    partial = final.with_name(final.name + ".partial")
    for f in (final, partial):
        if f.exists():
            sys.exit(f"error: {f} already exists; refusing to overwrite (delete it to rerun this chunk)")
    out.mkdir(parents=True, exist_ok=True)
    extra_cols = sorted({k for _, e, _ in parsed.values() for k in e})
    columns = ["table_row", *extra_cols, *score.ROW_COLUMNS, "config_json"]
    with open(partial, "x", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, restval="")
        w.writeheader()
        for i in range(start, stop):
            params, extras, run = parsed[i]
            for command in run["commands"]:
                try:
                    rec = score.score(params, command, ic=run["ic"], ic_seed=run["ic_seed"], config=config)
                except Exception as exc:  # noqa: BLE001 - score() should not raise; a failure must not kill the chunk
                    rec = {"command": command, "status": "exception", "error": f"{type(exc).__name__}: {exc}"}
                w.writerow({"table_row": i, **extras, **rec})
                fh.flush()
                print(f"row {i} {command}: {rec.get('status')} P/A {rec.get('pa_cycles', float('nan')):.4f} "
                      f"f {rec.get('frequency_hz', float('nan')):.4f} {rec.get('classification')} "
                      f"({rec.get('wall_time_s', float('nan')):.1f} s)", flush=True)
    partial.rename(final)
    print("wrote", final)


if __name__ == "__main__":
    main()
