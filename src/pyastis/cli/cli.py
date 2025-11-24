"""Command-line interface for pyastis."""

import cloup

from pyastis.version import __version__
from .parse import parse
from .model import model
from .convert import convert
from .pipeline import pipeline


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


if __name__ == "__main__":
    cli()
