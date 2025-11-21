"""Command-line interface for pyastis."""

import cloup

from pyastis.version import __version__
from .parse import parse
from .run import run


@cloup.group()
@cloup.version_option(__version__)
def cli():
    """pyastis - Python package for chromosome structure analysis."""
    pass


# Register commands
cli.add_command(parse)
cli.add_command(run)


if __name__ == "__main__":
    cli()
