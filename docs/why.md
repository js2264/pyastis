# Why pyastis?

[PASTIS](https://github.com/hiclib/pastis) infers the 3D structure of a genome
from a Hi-C contact map, with statistical models of how contact counts fall
with distance (Varoquaux *et al.*, 2014). It is a library: reading a map,
normalizing it, choosing a model and writing a structure that a viewer opens
are left to its user.

pyastis is that glue, as a command line:

- it reads the maps Hi-C pipelines write, `.cool` and `.mcool` files, a
  whole genome or a region;
- it normalizes them (ICE, with [iced](https://github.com/hiclib/iced)) and runs
  PASTIS's MDS estimate, then its Poisson or negative binomial refinement;
- it writes PDB files, a chain per chromosome, with the telomeres and any
  features you give it (centromeres) named, which PyMOL or ChimeraX open;
- it renders them to images with PyMOL.

Use PASTIS directly for what pyastis does not expose: its multiscale and
diploid models, its constraints, or its own options for each model.
