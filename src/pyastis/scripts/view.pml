# Load structure first - this will use the PDB file passed to PyMOL
# If running manually, replace with: load your_structure.pdb, chrom

bg_color white
hide everything

# Sticks for regular beads
show sticks, chrom and resn BED
set stick_radius, 0.025
set stick_quality, 10
color gray90, chrom and resn BED

# Chain coloring
color cyan, chain Q
color wheat, chain O
color palecyan, chain A

# Spheres for special beads
show spheres, chrom and (resn TEL or resn CEN)
set sphere_scale, 0.05
color yellow, chrom and resn TEL
color red, chrom and resn CEN

# Color individual beads
## color gray30, chrom and (resi 1739 or resi 1740 or resi 1741 or resi 1742 or resi 1743 or resi 1744)
## color cyan, chrom and (resi 87 or resi 88 or resi 89 or resi 90 or resi 91 or resi 92 or resi 93 or resi 94 or resi 95 or resi 96 or resi 97)
## color orange, chrom and (resi 2123 or resi 2124 or resi 2125 or resi 2126 or resi 2127 or resi 2128 or resi 2129 or resi 2130 or resi 2131 or resi 2132 or resi 2133)

orient
zoom visible
