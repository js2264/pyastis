"""
View command for pyastis CLI - wraps PyMOL script execution.
"""

import click
import subprocess
import shutil
from pathlib import Path
from typing import Optional, Dict, List


@click.command()
@click.argument("pdb_file", type=click.Path(exists=True, path_type=Path))
@click.argument("output_file", type=click.Path(path_type=Path))
@click.option("--chain-colors", multiple=True, help="Chain color assignments (format: chain:color, e.g., A:red B:blue)")
@click.option("--width", type=int, default=2400, help="Image width in pixels (default: 2400)")
@click.option("--height", type=int, default=1600, help="Image height in pixels (default: 1600)")
@click.option("--dpi", type=int, default=300, help="Image DPI (default: 300)")
@click.option("--verbose", "-v", is_flag=True, help="Show PyMOL command output")
def view(pdb_file: Path, output_file: Path, chain_colors: List[str], width: int, height: int, dpi: int, verbose: bool):
    """
    Generate high-quality chromosome structure images using PyMOL.

    PDB_FILE: Path to the PDB file containing the chromosome structure.
    OUTPUT_FILE: Path for the output image (PNG format).

    Examples:

        # Basic usage
        pyastis view structure.pdb figure.png

        # Custom chain colors
        pyastis view structure.pdb figure.png --chain-colors A:red --chain-colors B:blue

        # High resolution
        pyastis view structure.pdb figure.png --width 4800 --height 3200 --dpi 600

        # With verbose output
        pyastis view structure.pdb figure.png --verbose
    """

    # Check if PyMOL is available
    pymol_cmd = shutil.which("pymol")
    if pymol_cmd is None:
        click.echo("❌ PyMOL not found in PATH", err=True)
        click.echo("📦 Install PyMOL:")
        click.echo("   conda install -c conda-forge pymol-open-source")
        click.echo("   # or follow PyMOL installation instructions")
        return

    # Get the path to the view.py script
    try:
        import pyastis

        package_dir = Path(pyastis.__file__).parent
        view_script = package_dir / "scripts" / "view.py"

        if not view_script.exists():
            click.echo(f"❌ View script not found: {view_script}", err=True)
            return

    except Exception as e:
        click.echo(f"❌ Error locating view script: {e}", err=True)
        return

    # Prepare arguments for the PyMOL script
    script_args = [str(pdb_file), str(output_file)]

    # Add resolution parameters
    script_args.extend(["--width", str(width)])
    script_args.extend(["--height", str(height)])
    script_args.extend(["--dpi", str(dpi)])

    # Add chain color specifications
    for chain_color in chain_colors:
        if ":" not in chain_color:
            click.echo(f"⚠️  Warning: Invalid chain color format '{chain_color}' (expected chain:color)", err=True)
            continue
        script_args.append(chain_color)

    # Build the PyMOL command
    pymol_command = [pymol_cmd, "-c", str(view_script), "--"] + script_args  # Command line mode (no GUI)

    click.echo(f"🔬 Generating image: {pdb_file} → {output_file}")
    if chain_colors:
        click.echo(f"🎨 Chain colors: {', '.join(chain_colors)}")
    click.echo(f"📐 Resolution: {width}x{height} @ {dpi} DPI")

    if verbose:
        click.echo(f"🚀 Running: {' '.join(pymol_command)}")

    try:
        # Run PyMOL script
        result = subprocess.run(pymol_command, capture_output=not verbose, text=True, check=True)

        if verbose and result.stdout:
            click.echo("PyMOL output:")
            click.echo(result.stdout)

        # Check if output file was created
        if output_file.exists():
            file_size = output_file.stat().st_size
            click.echo(f"✅ Image generated successfully!")
            click.echo(f"📁 Output: {output_file.absolute()}")
            click.echo(f"📊 File size: {file_size / 1024:.1f} KB")
        else:
            click.echo("⚠️  PyMOL completed but output file not found", err=True)

    except subprocess.CalledProcessError as e:
        click.echo(f"❌ PyMOL execution failed (exit code {e.returncode})", err=True)
        if e.stdout:
            click.echo("STDOUT:", err=True)
            click.echo(e.stdout, err=True)
        if e.stderr:
            click.echo("STDERR:", err=True)
            click.echo(e.stderr, err=True)
        return

    except Exception as e:
        click.echo(f"❌ Unexpected error: {e}", err=True)
        return
