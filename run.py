"""Run the reported survey analyses using local public-use CDC inputs.

Individual-level files and all generated working files must be stored outside
this source package. Each phase can be resumed independently.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

PACKAGE = Path(__file__).resolve().parent
SOURCE = PACKAGE / "src"


def outside_package(path: Path) -> Path:
    path = path.expanduser().resolve()
    if path == PACKAGE or PACKAGE in path.parents:
        raise ValueError("Inputs and working files must be outside the source package")
    return path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def invoke(command: list[str], env: dict[str, str]) -> None:
    subprocess.run(command, env=env, check=True)


def prepare(work: Path, original: Path, extra: Path, env: dict[str, str]) -> None:
    if work.exists() and any(work.iterdir()):
        raise FileExistsError("Choose a new, empty working directory for preparation")
    if not original.is_dir() or not extra.is_dir():
        raise FileNotFoundError("Both CDC input roots must exist")
    work.mkdir(parents=True, exist_ok=True)
    for relative in ("stage1/local", "stage1/aggregates", "stage1/qa"):
        (work / relative).mkdir(parents=True, exist_ok=True)
    env["REPRO_ORIGINAL_INPUTS"] = str(original)
    env["REPRO_EXTRA_INPUTS"] = str(extra)
    invoke([sys.executable, str(SOURCE / "prepare_primary.py")], env)
    invoke([sys.executable, str(SOURCE / "prepare_common.py")], env)

    receipt = work / "stage1" / "qa" / "stage1_machine_receipt.json"
    stage1 = json.loads(receipt.read_text(encoding="utf-8"))
    manifest = {"prediction_ready": True, "duration_in_m0": False}
    for survey in ("NHIS", "NHANES"):
        path = work / "stage1" / "local" / f"{survey}_design.csv"
        expected = stage1["files"][survey]["sha256"]
        if not path.is_file() or sha256(path) != expected:
            raise ValueError(f"{survey} input is missing or failed its SHA-256 check")
        manifest[f"{survey}_path"] = str(path)
        manifest[f"{survey}_sha256"] = expected
    output = work / "stage1" / "qa" / "prediction_ready.json"
    output.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("PREPARATION_COMPLETE", flush=True)


def association(work: Path, rscript: str, env: dict[str, str]) -> None:
    data = work / "primary" / "local_model_inputs"
    if not all((data / f"{survey}_local.csv").is_file() for survey in ("NHANES", "NHIS")):
        raise FileNotFoundError("Run the preparation phase first")
    if any((data / f"{survey}_standardized.json").exists() for survey in ("NHANES", "NHIS")):
        raise FileExistsError("Association outputs exist; use a separate working directory")
    env["VERIFY_ROOT"] = str(data)
    env["POINTS_ONLY"] = "0"
    for survey in ("NHANES", "NHIS"):
        invoke([rscript, str(SOURCE / "association.R"), survey], env)
    print("ASSOCIATION_COMPLETE", flush=True)


def prediction(work: Path, rscript: str, workers: int, env: dict[str, str]) -> None:
    manifest = work / "stage1" / "qa" / "prediction_ready.json"
    if not manifest.is_file():
        raise FileNotFoundError("Run the preparation phase first")
    script = SOURCE / "prediction.R"
    env["PREDICTION_DIR"] = str(work / "prediction")
    env["PRED_PHASE1_MANIFEST"] = str(manifest)
    env["PRED_NHANES_MANIFEST"] = str(manifest)
    env["PRED_SCRIPT_PATH"] = str(script)
    env["PRED_WORKERS"] = str(workers)
    invoke([rscript, str(script), "--run"], env)
    print("PREDICTION_COMPLETE", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=("prepare", "association", "prediction", "all"), required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--original", type=Path, help="CDC original-input root")
    parser.add_argument("--extra", type=Path, help="CDC supplementary-input root")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = parser.parse_args()

    work = outside_package(args.work)
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["REPRO_WORK_DIR"] = str(work)
    if args.phase in ("prepare", "all"):
        if args.original is None or args.extra is None:
            parser.error("--original and --extra are required for preparation")
        prepare(work, outside_package(args.original), outside_package(args.extra), env)
    if args.phase in ("association", "all"):
        association(work, args.rscript, env)
    if args.phase in ("prediction", "all"):
        prediction(work, args.rscript, args.workers, env)


if __name__ == "__main__":
    main()

