# Concepts

The ideas pyastis is built on, and the words this documentation uses for them.

- **Contact map.** A Hi-C experiment counts how often each pair of regions of
  the genome was found in contact. Binned at a resolution (16 kb, say), it is a
  square matrix of counts, one row and one column per **bin**.
- **Bead.** In a structure, each bin is a point in 3D, a bead; consecutive beads
  of a chromosome are joined, so each chromosome is a chain.
- **Filtering and ICE normalization.** The bins with the fewest contacts
  (`--percentage-to-filter`, 2 % by default) are left out, and the counts are
  balanced by iterative correction (ICE) so that every bin has the same total
  of contacts, removing the biases of each bin (`--max-ice-iter`).
- **MDS.** Multidimensional scaling turns the normalized counts into
  distances, and places the beads so that their distances fit them: a first
  structure, quick to compute (`--mds-only` stops there).
- **Refinement.** PASTIS then fits the structure to the raw counts with a
  statistical model of how the count of a pair falls with the distance between
  its beads, as `beta × distance ^ alpha` (`--alpha`, `--beta`): a
  **Poisson** model, or a **negative binomial** one, which allows for counts
  more dispersed than Poisson's. It starts from the MDS structure.
- **Telomeres and annotations.** The first and the last bead of each chromosome
  are its telomeres. A BED file of features, such as centromeres, names the beads
  they overlap; both show in the PDB file's residue names and in the images.
- **Seed.** MDS starts from random positions, and the refinement from MDS's
  structure: `--seed` makes a structure reproducible. Different seeds give
  different structures, equally consistent with the map.
