"""
PyDNA Analyzer CLI package.

Modern command-line interface for personal genomics analysis.
"""

from __future__ import annotations

import typer

from pydna_analyzer.cli.commands import register_commands
from pydna_analyzer.cli.display import console

app = typer.Typer(
    name="pydna-analyzer",
    help="🧬 PyDNA Analyzer: Personal genomics toolkit for DTC DNA analysis",
    add_completion=False,
)

register_commands(app)

__all__ = ["app", "console"]
