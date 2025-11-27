import sys
import os
from pymol import cmd

# Parse arguments
pdb_file = sys.argv[1] if len(sys.argv) > 1 else "out.nb.pdb"
output_file = sys.argv[2] if len(sys.argv) > 2 else "output.png"

# Default settings
width = 2400
height = 1600
dpi = 300
chain_colors = {}

# Parse optional arguments
i = 3
while i < len(sys.argv):
    arg = sys.argv[i]

    if arg == "--width" and i + 1 < len(sys.argv):
        width = int(sys.argv[i + 1])
        i += 2
    elif arg == "--height" and i + 1 < len(sys.argv):
        height = int(sys.argv[i + 1])
        i += 2
    elif arg == "--dpi" and i + 1 < len(sys.argv):
        dpi = int(sys.argv[i + 1])
        i += 2
    elif ":" in arg:
        # Chain color specification
        chain, color = arg.split(":")
        chain_colors[chain] = color
        i += 1
    else:
        i += 1

# Load structure
cmd.load(pdb_file, "chrom")

# Initial setup
cmd.bg_color("white")
cmd.hide("everything")

# Show chromosomes as sticks
cmd.show("sticks", "chrom and resn BED")
cmd.set("stick_radius", 0.015)
cmd.set("stick_quality", 10)
cmd.color("gray90", "chrom and resn BED")

# Color by chromosome (use provided colors or defaults)
default_colors = {"Q": "cyan"}
for chain, color in {**default_colors, **chain_colors}.items():
    cmd.color(color, f"chain {chain}")

# Show centromeres and telomeres as spheres
cmd.show("spheres", "chrom and (resn TEL or resn CEN)")
cmd.set("sphere_scale", 0.01)
cmd.color("yellow", "chrom and resn TEL")
cmd.color("red", "chrom and resn CEN")

# Adjust view
cmd.orient()
cmd.zoom("visible")

# Ray trace and save
cmd.ray(width, height)  # Use specified resolution
cmd.png(output_file, dpi=dpi)  # Save with specified DPI
cmd.quit()  # Exit PyMOL
