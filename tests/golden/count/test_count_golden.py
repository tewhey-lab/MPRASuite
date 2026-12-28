"""The counting stage against the legacy scripts.

`complete/` and `gaps/` hold inputs (make_inputs.py) and what the unmodified legacy scripts made of
them (run_legacy.sh). The legacy presets must reproduce those files; tables are compared after
sorting by barcode, because Perl writes rows in random order.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

from mprasuite.cli import main
from mprasuite.count.samples import read_samples

HERE = Path(__file__).parent
ORIENTATION = {"complete": 2, "gaps": 1}


def run(command, **options):
    words = [command, "--preset", "mprasuite-dev"]
    for name, value in options.items():
        words += ["--" + name.replace("_", "-")] + ([] if value is True else [str(value)])
    result = CliRunner().invoke(main, words)
    assert result.exit_code == 0, result.output
    return result


@pytest.fixture(scope="module", params=list(ORIENTATION))
def dataset(request, tmp_path_factory):
    """Name of a data set, the output directory and the messages of count-compile."""
    data, out = HERE / request.param, tmp_path_factory.mktemp(request.param)
    shared = {"outdir": out, "threads": 2}
    for sample in read_samples(data / "acc_id.txt"):
        fastqs = ",".join(str(data / name) for name in sample.fastqs)
        orientation = ORIENTATION[request.param]
        run(
            "count-barcodes", fastq=fastqs, sample=sample.replicate, barcode_orientation=orientation, **shared
        )
    files = {"dictionary": data / "dictionary.parsed", "samples": data / "acc_id.txt", "barcodes_dir": out}
    result = run("count-compile", **files, id="OL", write_tags=True, reproduce_errors=True, **shared)
    return request.param, out, result.stderr


def test_every_legacy_file_is_reproduced(dataset):
    name, out, _ = dataset
    expected = sorted((HERE / name / "expected").iterdir())
    assert len(expected) > 8
    for file in expected:
        text = file.read_text()
        if file.name == "OL.count" and name == "complete":
            # compile_bc_cs.pl labels this column "cs" even when it holds MD strings
            text = text.replace("\tcs\t", "\tMD\t", 1)
        if (file.name, name) != ("OL.stats", "gaps"):
            assert (out / file.name).read_text() == text, file.name


def test_statistics_are_right_where_awk_was_not(dataset):
    name, out, messages = dataset
    rows = [line.split("\t") for line in (out / "OL.stats").read_text().splitlines()]
    if name == "complete":
        assert "3 too high" in messages
        return
    legacy = [line.split("\t") for line in (HERE / "gaps/expected/OL.stats").read_text().splitlines()]
    assert legacy[1][:2] + legacy[1][6:8] == ["293T-r2", "", "58", "400"]  # it has 29 barcodes and 200 reads
    assert "293T-r2, plasmid_r1, K562_r1: not all of the flags" in messages
    assert rows == [
        ["293T-r1", "", "28", "168", "184", "91.30", "42", "200", "84.00"],
        ["293T-r2", "", "29", "200", "200", "100.00", "29", "200", "100.00"],
        ["plasmid_r1", "", "27", "175", "175", "100.00", "35", "200", "87.50"],
        ["K562_r1", "", "0", "0", "0", "NA", "16", "200", "0.00"],
        ["plasmid_r2", "", "22", "167", "185", "90.27", "38", "200", "83.50"],
    ]


@pytest.mark.legacy
@pytest.mark.parametrize("name", list(ORIENTATION))
def test_expected_files_are_what_the_legacy_scripts_write(name, tmp_path):
    """Set MPRASUITE_LEGACY_EXEC to a command prefix that runs a program in the legacy container, e.g.
    "apptainer exec -B /projects mprasuite_latest.sif"."""
    prefix = os.environ.get("MPRASUITE_LEGACY_EXEC")
    if not prefix or not shutil.which(prefix.split()[0]):
        pytest.skip("MPRASUITE_LEGACY_EXEC is not set")
    script = [str(HERE / "run_legacy.sh"), str(HERE / name), str(ORIENTATION[name]), str(tmp_path)]
    subprocess.run([*prefix.split(), "bash", *script], check=True)
    expected = HERE / name / "expected"
    assert {f.name: f.read_text() for f in tmp_path.iterdir()} == {
        f.name: f.read_text() for f in expected.iterdir()
    }
