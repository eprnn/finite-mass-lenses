# Finite mass sheets and distance rescaling in wave-optical gravitational lensing

**Edition v1.0.1.** This typesetting patch aligns the first-page AI disclosure notice with the abstract. It keeps the research and replay instructions from v1.0.0. Historical links in the guide identify their original editions.

[GitHub release](https://github.com/eprnn/finite-mass-lenses/releases/tag/v1.0.1) · [alphaXiv](https://www.alphaxiv.org/abs/2611.finite-mass-lensesv2) · [Earlier edition](https://github.com/eprnn/finite-mass-lenses/releases/tag/v1.0.0)

# Finite mass sheets and distance rescaling in wave-optical gravitational lensing

Preprint source, 30 November 2026. The LaTeX source, shared style and computational supplement travel together.

## Build the manuscript

With Tectonic 0.17.0 and its standard TeX bundle installed, run the following from the extracted directory.

```sh
SOURCE_DATE_EPOCH=1795996800 tectonic --untrusted finite-mass-lenses.tex
```

The manuscript PDF was built with SOURCE_DATE_EPOCH set to 1795996800. Tectonic fetches uncached TeX inputs. The PDF uses embedded text and mathematical fonts. Differences in TeX engines or input versions can affect layout and binary hashes.

## Replay the computational examples

From the extracted directory run the following with Python 3.12 and uv installed.

```sh
uv run --no-project --python 3.12 --with python-flint==0.9.0 --with mpmath==1.4.1 python reproduction/reproduce.py
```

The supplement supplies the expected output and describes the scope of each calculation. The continuum theorems are analytic. The script exercises selected exact bounds, point-lens controls and integrals. All numerical examples in the archive use synthetic lens profiles.
