"""
View command for pyastis CLI - uses PyMOL Python API directly.
"""

from pathlib import Path

import click
import pymol
from pymol import cmd


def parse_chain_colors(chain_color_specs: list[str]) -> dict[str, str]:
    """
    Parse chain color specifications.

    Args:
        chain_color_specs: List of "chain:color" strings

    Returns:
        Dictionary mapping chain names to colors
    """
    chain_colors = {}
    for spec in chain_color_specs:
        if ":" not in spec:
            click.echo(f"⚠️  Warning: Invalid chain color format '{spec}' (expected chain:color)", err=True)
            continue
        chain, color = spec.split(":", 1)
        chain_colors[chain.strip()] = color.strip()
    return chain_colors


def generate_pymol_image(
    pdb_file: Path,
    output_file: Path,
    width: int = 2400,
    height: int = 1600,
    dpi: int = 300,
    chain_colors: dict[str, str] | None = None,
    verbose: bool = False,
) -> bool:
    """
    Generate a chromosome structure image using PyMOL Python API.

    Args:
        pdb_file: Path to PDB file
        output_file: Path for output image
        width: Image width in pixels
        height: Image height in pixels
        dpi: Image DPI
        chain_colors: Optional dictionary of chain-to-color mappings
        verbose: Print detailed progress

    Returns:
        True if successful, False otherwise
    """
    if verbose:
        click.echo("🔧 Initializing PyMOL...")
    # pymol reads pymol_argv when it launches, an attribute its module does not declare.
    pymol.pymol_argv = ["pymol", "-c"]  # ty: ignore[missing-attribute]
    pymol.finish_launching()
    cmd.delete("all")

    # Load structure
    if verbose:
        click.echo(f"📂 Loading structure: {pdb_file}")
    cmd.load(str(pdb_file), "chrom")

    # Initial setup
    if verbose:
        click.echo("🎨 Applying visualization settings...")
    cmd.bg_color("white")
    cmd.hide("everything")
    cmd.show("sticks", "chrom and resn BED")
    cmd.set("stick_radius", 0.015)
    cmd.set("stick_quality", 10)
    cmd.color("gray90", "chrom and resn BED")

    # Apply custom chain colors if provided
    if chain_colors:
        if verbose:
            click.echo(f"🎨 Applying chain colors: {chain_colors}")
        for chain, color in chain_colors.items():
            selection = f"chrom and chain {chain}"
            cmd.color(color, selection)

    # Show telomeres as yellow spheres and centromeres as red spheres
    cmd.show("spheres", "chrom and resn TEL")
    cmd.set("sphere_scale", 0.01)
    cmd.color("yellow", "chrom and resn TEL")
    cmd.show("spheres", "chrom and resn CEN")
    cmd.color("red", "chrom and resn CEN")

    # Adjust view
    if verbose:
        click.echo("📐 Adjusting camera view...")
    cmd.orient()
    cmd.zoom("visible")

    # Render and save image
    if verbose:
        click.echo(f"🖼️  Rendering image ({width}x{height} @ {dpi} DPI)...")
    cmd.viewport(width, height)
    cmd.ray(width, height)
    cmd.png(str(output_file), dpi=dpi)
    if verbose:
        click.echo("✅ Image rendering complete")

    # Cleanup
    cmd.delete("all")
    pymol.cmd.quit()

    return True


@click.command()
@click.argument("pdb_file", type=click.Path(exists=True, path_type=Path))
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--chain-colors", multiple=True, help="Chain color assignments (format: chain:color, e.g., A:red B:blue)")
@click.option("--width", type=int, default=2400, help="Image width in pixels (default: 2400)")
@click.option("--height", type=int, default=1600, help="Image height in pixels (default: 1600)")
@click.option("--dpi", type=int, default=300, help="Image DPI (default: 300)")
@click.option("--verbose", "-v", is_flag=True, help="Show detailed progress")
@click.option("--script", is_flag=True, help="Only print the script being run without generating an image")
def view(
    pdb_file: Path, output_file: Path, chain_colors: list[str], width: int, height: int, dpi: int, verbose: bool, script: bool
):
    """
    Generate high-quality chromosome structure images using PyMOL Python API.

    PDB_FILE: Path to the PDB file containing the chromosome structure.
    OUTPUT_FILE: Path for the output image (PNG format).

    This command uses PyMOL's Python API to render publication-quality images
    of chromosome structures with automatic highlighting of telomeres and
    centromeres.

    Examples:

        # Basic usage
        pyastis view structure.pdb figure.png

        # Custom chain colors
        pyastis view structure.pdb figure.png --chain-colors A:red --chain-colors B:blue

        # High resolution for publication
        pyastis view structure.pdb figure.png --width 4800 --height 3200 --dpi 600

        # With verbose output
        pyastis view structure.pdb figure.png --verbose
    """
    if script:
        click.echo("👀 To visualize the structure in PyMOL, run `pymol` and execute the following commands in PyMol GUI:\n\n```")
        # display the text in white
        click.echo(
            """cmd.load(<pdb_file>, "chrom")
cmd.bg_color("white")
cmd.hide("everything")
cmd.show("sticks", "chrom and resn BED")
cmd.set("stick_radius", 0.015)
cmd.set("stick_quality", 10)
cmd.color("gray90", "chrom and resn BED")
cmd.show("spheres", "chrom and (resn TEL)")
cmd.set("sphere_scale", 0.01)
cmd.color("yellow", "chrom and resn TEL")
cmd.orient()
cmd.zoom("visible")\n```
            """
        )
        return

    # Validate inputs
    if width <= 0 or height <= 0:
        click.echo("❌ Width and height must be positive integers", err=True)
        return

    if dpi <= 0:
        click.echo("❌ DPI must be a positive integer", err=True)
        return

    # Parse chain colors
    chain_color_dict = parse_chain_colors(chain_colors)

    # Display configuration
    click.echo(f"🔬 Generating image: {pdb_file.name} → {output_file.name}")
    if chain_color_dict:
        click.echo(f"🎨 Chain colors: {', '.join(f'{c}:{col}' for c, col in chain_color_dict.items())}")
    click.echo(f"📐 Resolution: {width}x{height} @ {dpi} DPI")
    _ = generate_pymol_image(
        pdb_file=pdb_file,
        output_file=output_file,
        width=width,
        height=height,
        dpi=dpi,
        chain_colors=chain_color_dict,
        verbose=verbose,
    )
    file_size = output_file.stat().st_size
    click.echo("✅ Image generated successfully!")
    click.echo(f"📁 Output: {output_file.absolute()}")
    click.echo(f"📊 File size: {file_size / 1024:.1f} KB")
