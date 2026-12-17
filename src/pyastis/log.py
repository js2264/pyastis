"""What pyastis tells as it runs: on stderr, and in the log file of a pipeline run.

The package's modules log to the ``pyastis`` logger, or to one of its children
(``pyastis.pastis3d``…); only the command line attaches handlers
(CONVENTIONS.md § 5 and § 11):

- every command logs to stderr (:func:`configure`): INFO and above; DEBUG too
  with ``-v``; WARNING and above with ``-q``;
- ``pyastis pipeline`` also writes the log file of its run, beside its outputs
  (:func:`log_file_name`, :func:`start_log_file`, :func:`end_log_file`):
  hicstuff's header, then a line per record, INFO and above (DEBUG too with
  ``-v``; ``-q`` never limits it).

The log file is part of the command line's interface (CONVENTIONS.md § 18):
its name, its header's keys, and the lines that ``pyastis report`` reads
(:data:`CONTACT_MAP_LINE`, :data:`FILTERED_LINE`) change only with a changelog
entry.
"""

from __future__ import annotations

import logging
import shlex
import sys
import time
from pathlib import Path

import click

logger = logging.getLogger("pyastis")

#: A record of the log file: hicstuff's format.
FILE_FORMAT = "%(asctime)s :: %(levelname)s :: %(message)s"
#: The dates of the log file's records.
DATE_FORMAT = "%Y-%m-%d,%H:%M:%S"
#: A record on stderr: metaTOR's format.
STDERR_FORMAT = "%(levelname)s :: %(message)s"

#: The tool's name in the header and the name of a log file.
TOOL = "pyastis"

#: The line that tells the size of a contact map, which ``pyastis report``
#: reads in a run's log (see pyastis.pastis3d.load_contact_data).
CONTACT_MAP_LINE = "Contact map: {bins} bins, {contacts} contacts between different bins"
#: The line that tells how many bins the filter left out (see
#: pyastis.pastis3d.normalize_contacts), which ``pyastis report`` reads too.
FILTERED_LINE = "Filtered out: {filtered} of {bins} bins, with the fewest contacts"


class _Stderr(logging.StreamHandler):
    """The handler that :func:`configure` attaches, so that it finds it again."""


class _LogFile(logging.FileHandler):
    """The handler of a pipeline run's log file (see :func:`start_log_file`)."""


def configure(verbose: bool = False, quiet: bool = False) -> None:
    """Log pyastis's records to stderr, as every command does: INFO and above;
    DEBUG too with verbose; WARNING and above with quiet, which wins.

    The handler of an earlier call is replaced, so that the stream is the
    stderr of now (click's CliRunner swaps it); a log file's handler stays.
    """
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    for handler in list(logger.handlers):
        if isinstance(handler, _Stderr):
            logger.removeHandler(handler)
    handler = _Stderr(sys.stderr)
    handler.setLevel(logging.WARNING if quiet else logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter(STDERR_FORMAT))
    logger.addHandler(handler)


def duration(seconds: float) -> str:
    """A duration in whole seconds, as hicstuff writes it: 0h 17m 31s."""
    hours, rest = divmod(round(seconds), 3600)
    minutes, seconds = divmod(rest, 60)
    return f"{hours}h {minutes}m {seconds}s"


def log_file_name(prefix: str | Path, started: float | None = None) -> Path:
    """The log file of a run of output prefix ``prefix``: beside its outputs,
    ``<sample>.pyastis_<YYYYMMDDHHMMSS>.log``, the sample being the prefix's
    name and the time the run's start, in local time (CONVENTIONS.md § 11)."""
    prefix = Path(prefix)
    stamp = time.strftime("%Y%m%d%H%M%S", time.localtime(started))
    return prefix.parent / f"{prefix.name}.{TOOL}_{stamp}.log"


def command_line(ctx: click.Context) -> str:
    """The command line of the running command, as pyastis read it: its path
    (``pyastis pipeline``), its arguments, then each option given on the
    command line, in the order of its help."""
    # The root command is pyastis, whatever program name click was given.
    words = [TOOL, *ctx.command_path.split()[1:]]
    options = []
    for param in ctx.command.params:
        value = ctx.params.get(param.name)
        if isinstance(param, click.Argument):
            words.append(str(value))
            continue
        if ctx.get_parameter_source(param.name) is not click.core.ParameterSource.COMMANDLINE:
            continue
        name = max(param.opts, key=len)
        if getattr(param, "is_flag", False):
            if value:
                options.append(name)
        elif getattr(param, "multiple", False):
            for item in value or ():
                options += [name, str(item)]
        else:
            options += [name, str(value)]
    return shlex.join(words + options)


def command_parameters(ctx: click.Context) -> list[tuple[str, object]]:
    """The parameters of the running command, as the log's header lists them:
    in the order of its help, the name of each (its long option without the
    dashes, or the argument's name) and its value, as given or by default."""
    found = []
    for param in ctx.command.params:
        if param.name is None or param.name not in ctx.params:
            continue
        long = [opt[2:] for opt in param.opts if opt.startswith("--")]
        found.append((long[0] if long else param.name, ctx.params[param.name]))
    return found


def start_log_file(path: str | Path, ctx: click.Context, verbose: bool = False) -> float:
    """Start the log file of a pipeline run at path, as hicstuff starts its
    own: the tool and its version, the date, the command line (cmd) and the
    value of each parameter, then a line of dashes. Then every record of the
    run goes there: INFO and above, DEBUG too with verbose.

    Returns
    -------
    float
        When the run started, which the log's last line counts from (see
        :func:`end_log_file`).
    """
    from . import __version__

    started = time.monotonic()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = [
        f"## {TOOL}: v{__version__} log file",
        f"## date: {time.strftime('%Y-%m-%d %H:%M:%S')}",
        f"## cmd: {command_line(ctx)}",
        *(f"## {name}: {value}" for name, value in command_parameters(ctx)),
        "---",
    ]
    path.write_text("\n".join(header) + "\n", encoding="utf-8")
    handler = _LogFile(path, mode="a", encoding="utf-8")
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter(FILE_FORMAT, datefmt=DATE_FORMAT))
    logger.setLevel(logging.DEBUG)
    logger.addHandler(handler)
    return started


def flush_log_file() -> None:
    """Write out what the log file's handler holds, so that the file can be read."""
    for handler in logger.handlers:
        if isinstance(handler, _LogFile):
            handler.flush()


def end_log_file(started: float | None, what: str | None = None, where: str | None = None) -> None:
    """End the log file of a run, as hicstuff ends its own: what the run wrote
    (where), and how long it took since started (see :func:`start_log_file`);
    then close it. Without what, the file is closed without a last line, as
    when the run stops on an error that is logged already."""
    if what is not None and started is not None:
        logger.info(f"{what} after {duration(time.monotonic() - started)}" + (f": {where}" if where else "."))
    for handler in list(logger.handlers):
        if isinstance(handler, _LogFile):
            logger.removeHandler(handler)
            handler.close()
