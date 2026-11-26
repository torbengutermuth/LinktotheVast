"""Command-line entry point; pipeline commands will be added as components land."""

import typer

app = typer.Typer(
    name="bioactivity-linker",
    help="Prepare and link bioactivity and structure data.",
    no_args_is_help=True,
)
