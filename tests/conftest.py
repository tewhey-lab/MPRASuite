"""Settings and fixtures shared by all tests."""

import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent
sys.path[:0] = [str(TESTS / "golden" / "pipeline"), str(TESTS / "encode")]

import harness  # noqa: F401  decides whether the source tree or the installed package is tested


def pytest_addoption(parser):
    parser.addoption("--no-skips", action="store_true",
                     help="fail if a test is skipped; use it before a release, when nothing may be missing")


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    skipped = len(terminalreporter.stats.get("skipped", []))
    if skipped and config.getoption("--no-skips"):
        terminalreporter.section("--no-skips")
        terminalreporter.line(f"{skipped} tests were skipped: this run counts as failed")


def pytest_sessionfinish(session, exitstatus):
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    if session.config.getoption("--no-skips") and exitstatus == 0 and reporter and reporter.stats.get("skipped"):
        session.exitstatus = 1
