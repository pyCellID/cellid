# cellid

Cell-ID segments cells in microscopy images, tracks them over time and measures their
fluorescence. This site documents the Cell-ID code shared by
[pyCellID](https://github.com/pyCellID/pyCellID) and
[rcell2](https://github.com/darksideoftheshmoo/rcell2): how to use it, how it behaves, and
how it is built.

- **I want to process my images** → start with the [tutorial](user/tutorial.md), then the
  [user guide](user/index.md): how a run works, choosing the image type, setting the
  parameters, reading the results.
- **I want to understand or change the code** → [Developer guide](developer/index.md):
  the behaviour catalogue, the test suite and the C reference.

```{toctree}
:maxdepth: 2
:caption: Contents

user/index
developer/index
```

Cell-ID was written by Andrew Gordon and colleagues (Gordon et al., *Nature Methods*
4:175-181, 2007; [doi:10.1038/nmeth1008](https://doi.org/10.1038/nmeth1008)). This
repository started from version 1.5.0, as distributed with rcell2 (Méndez et al., *Current
Protocols* 3:e726, 2023; [doi:10.1002/cpz1.726](https://doi.org/10.1002/cpz1.726)), and
holds version 1.6.0: the code reorganized into modules and short functions, with the same
results for bright-field images and crashes and silent errors fixed; the few outputs that
change are fixed bugs, listed in the changelog.
