"""Command-line interface for pyastis."""

import cloup

from .. import __version__
from .convert import convert
from .model import model
from .parse import parse
from .pipeline import pipeline
from .report import report
from .view import view


@cloup.group()
@cloup.version_option(__version__)
def cli():
    """pyastis - Python package for chromosome structure analysis."""
    pass


# Register commands
cli.add_command(pipeline)
cli.add_command(parse)
cli.add_command(model)
cli.add_command(convert)
cli.add_command(view)
cli.add_command(report)


if __name__ == "__main__":
    cli()
