"""The workflow, its parameter schema, the command line tool and the documentation must agree.

Needs no Nextflow. Run with: pytest tests/nextflow
"""

import importlib
import itertools
import json
import re
import tomllib
from pathlib import Path

import click
import pytest

import mprasuite
from mprasuite import presets
from mprasuite.cli import COMMANDS
from mprasuite.model.cli import _check_design

ROOT = Path(__file__).resolve().parents[2]
SCHEMA = json.loads((ROOT / "nextflow_schema.json").read_text())
PARAMETERS = {name: spec for group in SCHEMA["$defs"].values() for name, spec in group["properties"].items()}
CONTRADICTIONS = json.loads((ROOT / "tests/nextflow/data/contradictions.json").read_text())
AREAS = {"match": ["match"], "count": ["count-barcodes", "count-compile"], "model": ["model"]}
# Library reads and counting reads have the barcode in different places, so each kind has parameters of its own
COUNT_NAMES = {"barcode_orientation": "count_barcode_orientation", "barcode_offset": "count_barcode_offset"}


def config_parameters() -> dict:
    block = re.search(r"^params \{\n(.*?)^\}", (ROOT / "nextflow.config").read_text(), re.DOTALL | re.MULTILINE).group(1)
    literal = {"null": None, "true": True, "false": False}
    pairs = re.findall(r"^\s+(\w+)\s+= (.+)$", block, re.MULTILINE)
    return {name: literal[value] if value in literal else int(value) if value.isdigit() else value.strip("'") for name, value in pairs}


def command(name: str) -> click.Command:
    module, function = COMMANDS[name].split(":")
    return getattr(importlib.import_module(module), function)


def accepts(name: str, option: str) -> bool:
    """Whether the real command takes an option as the schema spells it: '--gzip true', '--no-gzip' or '--max-error'."""
    flag, *value = option.split()
    for parameter in command(name).params:
        if flag in parameter.opts + parameter.secondary_opts:
            return bool(value) != getattr(parameter, "is_flag", False)
    return False


def test_config_declares_every_parameter_with_the_default_of_the_schema():
    assert config_parameters() == {name: spec.get("default") for name, spec in PARAMETERS.items()}


def test_schema_offers_every_preset_and_alias():
    assert PARAMETERS["preset"]["enum"] == [*presets.PRESETS, *presets.ALIASES]


@pytest.mark.parametrize("area", AREAS)
def test_every_preset_option_has_a_parameter_of_the_same_name(area):
    for option in presets.PRESETS["v2"][area]:
        name = COUNT_NAMES.get(option, option) if area == "count" else option
        assert name in PARAMETERS, f"{option} is in presets.py but not in nextflow_schema.json"
        assert set(AREAS[area]) & set(PARAMETERS[name]["commands"]), f"{name} does not reach the {area} commands"


@pytest.mark.parametrize("name", [name for name, spec in PARAMETERS.items() if "commands" in spec])
def test_commands_take_the_options_of_the_schema(name):
    spec = PARAMETERS[name]
    for target, option in spec["commands"].items():
        spellings = option if spec["type"] == "boolean" else [f"{option} VALUE"]
        for spelling in filter(None, spellings):
            assert accepts(target, spelling), f"mprasuite {target} does not take {spelling}"


def workflow_commands() -> list[str]:
    """The commands main.nf builds an option string for."""
    line = re.search(r"^\s*def commands = \[(.*)\]$", (ROOT / "main.nf").read_text(), re.MULTILINE).group(1)
    return re.findall(r"'([a-z-]+)'", line)


@pytest.mark.parametrize("name", workflow_commands())
def test_every_command_of_the_workflow_takes_a_preset(name):
    """commandOptions() in subworkflows/local/parameters.nf puts --preset in front of every command it builds.

    A command without one therefore fails the moment the pipeline reaches it, and nothing else notices until
    then: `barcode-model` shipped that way."""
    assert accepts(name, "--preset VALUE"), f"mprasuite {name} does not take --preset"


@pytest.mark.parametrize("name", [name for name, spec in PARAMETERS.items() if "commands" in spec and spec["type"] != "boolean"])
def test_commands_accept_every_value_that_the_schema_accepts(name):
    """Otherwise a wrong value is only found when its command runs, which may be hours later."""
    spec = PARAMETERS[name]
    for target, option in spec["commands"].items():
        kind = next(parameter.type for parameter in command(target).params if option in parameter.opts)
        if isinstance(kind, click.Choice):
            assert spec["enum"] == list(kind.choices)
        elif isinstance(kind, (click.IntRange, click.FloatRange)):
            lowest = min(spec["enum"]) if "enum" in spec else spec.get("minimum", spec.get("exclusiveMinimum"))
            highest = max(spec["enum"]) if "enum" in spec else spec.get("maximum")
            assert kind.min is None or lowest >= kind.min, f"{target} {option}: at least {kind.min}"
            assert not kind.min_open or "exclusiveMinimum" in spec, f"{target} {option}: greater than {kind.min}"
            assert kind.max is None or highest <= kind.max, f"{target} {option}: at most {kind.max}"


@pytest.mark.parametrize("module", sorted((ROOT / "modules/local").glob("*.nf")), ids=lambda path: path.stem)
def test_commands_take_the_options_written_in_the_modules(module):
    text = module.read_text()
    for call in re.findall(r"^    mprasuite ([a-z-]+) (.*?)\n\n", text, re.DOTALL | re.MULTILINE):
        target, arguments = call
        # options that depend on an optional input are assembled above the call
        optional = re.findall(r'\? "(--[a-z0-9-]+) ', text)
        for option in optional + re.findall(r"--[a-z0-9-]+", arguments):
            assert accepts(target, f"{option} VALUE"), f"mprasuite {target} does not take {option}"


def refusal(given: dict) -> str | None:
    """Why the model command refuses these options, or None."""
    given = dict(given)
    try:
        _check_design(
            presets.options(given.pop("preset"), "model", **given),
            {"paired": None, "glm_design": None} | given,
        )
    except (ValueError, click.UsageError) as exc:
        return str(exc)
    return None


@pytest.mark.parametrize("case", CONTRADICTIONS["cases"], ids=lambda case: case["name"])
def test_options_that_exclude_each_other(case):
    """contradiction_cases.nf checks that the workflow refuses the same options."""
    reason = refusal(case["given"])
    assert reason is None if case["command"] is None else case["command"] in reason


@pytest.mark.parametrize("preset", [*presets.PRESETS, *presets.ALIASES])
def test_workflow_and_model_refuse_the_same_combinations(preset):
    names, values = zip(*CONTRADICTIONS["values"].items())
    refused = sum(
        refusal({"preset": preset, **dict(zip(names, chosen))}) is not None
        for chosen in itertools.product(*values)
    )
    assert refused == CONTRADICTIONS["refused"][preset]


def test_versions_agree():
    config = (ROOT / "nextflow.config").read_text()
    version = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    assert mprasuite.__version__ == version
    assert re.search(r"^\s+version\s+= '(.+)'", config, re.MULTILINE).group(1) == version
    assert re.search(r"process.container = '.+:(.+)'", config).group(1) == version
    assert re.search(r"^name: mprasuite-(.+)$", (ROOT / "containers/environment.yml").read_text(), re.MULTILINE).group(1) == version


@pytest.mark.parametrize("name", PARAMETERS)
def test_usage_documents_the_parameter(name):
    assert f"`--{name}`" in (ROOT / "docs/USAGE.md").read_text()
