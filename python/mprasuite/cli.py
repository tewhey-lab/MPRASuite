"""`mprasuite` command line. Each area contributes its commands from its own module."""

from __future__ import annotations

import importlib
import os
import signal
import tempfile

import click

from . import __version__

# Avoid shared /tmp/matplotlib permission collisions or unwritable $HOME in containers/HPC
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), f"matplotlib-{os.getuid()}-{os.getpid()}"))
# The same for numba, which the barcode model compiles with cache=True: without a writable directory it stops with
# "cannot cache function". No process id here, unlike matplotlib above, because the point of the cache is that the
# next run finds it: compiling the kernels again costs minutes.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), f"numba-{os.getuid()}"))

# command name -> "module:function"; imported on use so that `mprasuite --help` stays fast
COMMANDS = {
    "match": "mprasuite.match.cli:match",
    "count-barcodes": "mprasuite.count.cli:count_barcodes",
    "count-compile": "mprasuite.count.cli:count_compile",
    "model": "mprasuite.model.cli:model",
    "barcode-model": "mprasuite.barcode.cli:barcode_model",
    "compare": "mprasuite.compare:compare",
    "simulate": "mprasuite.simulate:simulate",
    "qc-match": "mprasuite.match.qc:qc_match",
    "qc-count": "mprasuite.count.qc:qc_count",
    "report": "mprasuite.report:report",
    "export": "mprasuite.methods.export:export",
    "compare-methods": "mprasuite.methods.agreement:compare_methods",
}


class LazyGroup(click.Group):
    def list_commands(self, ctx):
        return list(COMMANDS)

    def get_command(self, ctx, name):
        if name not in COMMANDS:
            return None
        module, func = COMMANDS[name].split(":")
        return getattr(importlib.import_module(module), func)

    def format_commands(self, ctx, formatter):
        rows = []
        for name in COMMANDS:
            try:
                rows.append((name, self.get_command(ctx, name).get_short_help_str(80)))
            except ImportError:
                continue
        with formatter.section("Commands"):
            formatter.write_dl(rows)


@click.group(cls=LazyGroup, context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="mprasuite")
def main():
    """MPRA analysis: match barcodes to oligos, count barcodes, model activity and allelic skew."""


def run():
    # Native code works for minutes before it returns to Python, which could only then react to Ctrl-C.
    # Output files get their final name when they are complete, so it is safe to stop at once.
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    main()


if __name__ == "__main__":
    run()
