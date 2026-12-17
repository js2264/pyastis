"""Options that every command shares (CONVENTIONS.md § 10)."""

import cloup

#: -v/--verbose: debug messages too, on stderr and in a pipeline run's log file.
verbose_option = cloup.option(
    "--verbose",
    "-v",
    is_flag=True,
    help="Debug messages too, on stderr (and in the log file of a pipeline run).",
)

#: -q/--quiet: warnings and errors only, on stderr; never in a log file.
quiet_option = cloup.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Warnings and errors only on stderr: no progress messages.",
)
