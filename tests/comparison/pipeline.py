"""Runs the pipeline of this source tree for the comparisons with other programs."""

from __future__ import annotations

import hashlib
import os
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))  # for the scripts that import this one

DATE = "20000101"
CODE = ("main.nf", "nextflow.config", "bin", "conf", "modules", "python", "subworkflows", "workflows")
# The command mprasuite is that of the source tree. Containers and conda environments, which `--nextflow` can ask for, are for the R packages
# only, whose modules name their own. An environment with MPRASuite would be made once, and keep the code of that day.
CONFIG = "process.container = null\nprocess.conda = null\n"


def version() -> str:
    """Identifies the code. Nextflow does not see a change in the source tree, and would take the results of the old code from its cache."""
    digest = hashlib.sha256()
    for path in map(ROOT.joinpath, CODE):
        for file in [path] if path.is_file() else sorted(p for p in path.rglob("*") if p.is_file() and "__pycache__" not in p.parts):
            digest.update(str(file.relative_to(ROOT)).encode() + b"\0" + file.read_bytes())
    return digest.hexdigest()


def run(folder: Path, work: Path, options: list[str], nextflow: str) -> Path:
    """Runs the pipeline in `folder`, and returns the folder of its results. `nextflow`: more options of `nextflow run`, such as the profile."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "source.config").write_text(CONFIG)
    code, last = version(), folder / "code_version"
    resume = ["-resume"] if last.exists() and last.read_text() == code else []
    last.write_text(code)
    command = ["nextflow", "run", str(ROOT / "main.nf"), *options, "--outdir", str(folder / "results"), "--date", DATE, "-w", str(work),
               "-c", str(folder / "source.config"), *resume, *shlex.split(nextflow)]  # fmt: skip
    print(shlex.join(command), flush=True)
    environment = os.environ | {"PATH": f"{ROOT / 'tests/nextflow/source'}{os.pathsep}{os.environ['PATH']}"}
    with open(folder / "nextflow.log", "w") as log:
        done = subprocess.run(command, cwd=folder, env=environment, stdout=log, stderr=subprocess.STDOUT, check=False)
    if done.returncode:
        raise SystemExit(f"the pipeline failed, see {folder / 'nextflow.log'}")
    return folder / "results"
