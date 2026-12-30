# Source, data and license manifest

## Directory boundary

This independent study uses the GNU General Public License, version 3 only, for its study code and optional contribution. Its [LICENSE](LICENSE) is the unchanged license text from the pinned PICASO wheel, SHA-256 `589ed823e9a84c56feb95ac58e7cf384626b9cbf4fda2a907bc36e103de1bad2`. Preserve it, the source notices, authorship information and corresponding source with copies. The license applies within this directory. It grants no rights to other projects in a parent repository or the external data. No warranty is provided.

PICASO is the work of **Natasha E. Batalha and the PICASO contributors**. All original copyrights and upstream notices remain with their holders. The package metadata declares GPL-3.0. This independent study implements a restricted computational path alongside the official package. The source added here and the contribution draft are changes prepared on 30 December 2026 UTC. The package source, binaries, reference tables and original data products are not distributed in this directory. No upstream maintainer has endorsed these changes. Follow the [PICASO citation guidance](https://natashabatalha.github.io/picaso/credit.html).

## Pinning and scope

| Item | Exact identifier and manifest | Use |
|---|---|---|
| PICASO | [PyPI 4.1](https://pypi.org/project/picaso/4.1/), [wheel.json](wheel.json), [code.json](code.json) | Original installed wheel, SHA-256 `b1fb0fc862e848d9410acbe26ca949cad2bb75cf239116978a6fd91cd4864b52`. Verify all 35 Python source files before running. |
| Source and reference files | [v4.1 source snapshot](https://github.com/natashabatalha/picaso/tree/16b428fb299bcf6663a29b828c0fdef376c6af66), [reference-files.json](reference-files.json) | Eleven external files, each pinned by URL, Git blob and SHA-256. Includes the August 2015 continuum table, configuration and reference metadata. The wheel differs from this Git tree in WIP_justplotit.py, data.py and justplotit.py. Prefer the wheel for execution. |
| Molecular absorption | [ExoMolOP, Chubb et al.](https://doi.org/10.1051/0004-6361/202038350), [sources.json](sources.json) | R=15,000 TauREx cross sections, H₂O POKAZATEL, CH₄ YT34to10 and CO₂ UCL-4000. Exact URLs, slices, pressure and wavenumber digests and all 336 cross-section row hashes. Cite ExoMol and the individual line lists when reusing the inputs. |
| NIRCam | [Ahrer et al.](https://arxiv.org/abs/2211.10489), [sources.json](sources.json) → cam | ERS 1366 F322W2 transmission data. The real-data comparison uses the reported depths and symmetric errors from the retained product. Synthetic tests use binning and errors. |
| NIRSpec | [Alderson et al.](https://arxiv.org/abs/2211.10488), [Rustamkulov et al.](https://arxiv.org/abs/2211.10487), [prospect/meta/modes.json](prospect/meta/modes.json) | G395H and PRISM wavelengths, reported widths where available, and errors for the simulated designs. |
| Body parameters | Mancini et al. (2018), [thermal/stellar.json](thermal/stellar.json) | Unique Mancini row from the NASA Exoplanet Archive planetary systems table. Mass, stellar radius and effective temperature only. The reference radius and pressure are model choices. |
| Mie calculation | [miepython](https://miepython.readthedocs.io/) 3.4.1 | Homogeneous spherical-particle efficiencies. The specified optical constants are assumptions. |
| Environment | [requirements.txt](requirements.txt) | CPython 3.12.14 on Linux x86-64, NumPy 2.5.5, SciPy 1.18.1, Numba 0.68.1. Exact package versions are recorded. No third-party dependency code is vendored. |
| Derived evidence | [record dictionary](evidence/README.md), [SHA256SUMS](SHA256SUMS) | Timings, numerical comparisons and derived summaries of simulations. These exclude raw measurement arrays, physical cross sections, stellar files, simulated spectra and opacity databases. |

This research made use of the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), operated by the California Institute of Technology under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program. Credit the original papers as well. Review the archive's [acknowledgment guidance](https://exoplanetarchive.ipac.caltech.edu/docs/acknowledge.html) and [ExoMol](https://www.exomol.com/) conditions before reuse. Public visibility alone does not establish permission to redistribute files.

## Preparing external inputs

Acquire files only through authorized access. The manifests are also the retrieval instructions. Keep the exact bytes of CSV files, including line endings and row order. The study does not contact the archives, create accounts or modify your input directory. A reader with no data can still run the offline audit and patch tests.

1. For every key in `reference-files.json`, save the file from its pinned URL under that relative key inside the input directory. For example, the reference configuration must be in the input directory's `reference/config.json`.
2. Save the responses at `sources.json → cam → tap → url` and `thermal/stellar.json → url` as `cam.csv` and `star.csv` in the input directory. For the design study also save `hi.csv` and `lo.csv` from the URLs in `prospect/meta/modes.json`. These are dynamic NASA TAP queries. If rows or formatting have changed, the checker will stop. Matching archived versions are required for the exact experiment. A different product requires an explicitly versioned new analysis.
3. For each gas in `sources.json`, use the original HDF5 file under the URL basename or a legally obtained, exact subset in `H2O.npz`, `CH4.npz`, `CO2.npz`. The NPZ option requires arrays named `p`, `T`, `wn`, `sig`. The axes are pressure in bar, temperature in kelvin and wavenumber in cm⁻¹. Use the following zero-based slices of the unmodified 22 × 27 × 76,744 cross-section dataset. No new bin centers are computed.

```python
p = h['p'][:16]
T = h['t'][4:11]
wn = h['bin_edges'][33952:45614]
sig = h['xsecarr'][:16, 4:11, 33952:45614]  # cm² per molecule
```

The row hashes use contiguous little-endian float64 bytes for the 11,662 wavenumbers. The first five temperatures, 500–900 K, use the array `digest`. The remaining two use `warm`. The core grid keeps 2.41 < 10⁴/wn < 4.03. The extended study uses all 11,662. The 16 pressures run from 10⁻⁵ to 1 bar. Input validity is checked before database insertion and the new molecular rows are compared to the originals after insertion. Never bypass a failed hash by editing the expected digest.

4. Run the preparation and validation commands in [README.md](README.md). The optional `python -B check_layout.py "$INPUTS"` round-trips the exact slices through local, sparsely allocated HDF5 containers with unpopulated values set to NaN. It tests indexing and deliberately corrupts one local test value per species to verify rejection. The originals are untouched. This does not validate current availability of full remote HDF5 products.

## Reuse conditions

The original measurement, opacity and calibration products remain under their respective terms. No authority to relicense or redistribute them is asserted. The only upstream document included verbatim is the GNU GPL license text. The study's simulation summaries describe the calculations above. Redistribution of archives produced by running the full workflow requires a separate rights check. Keep the input directory and generated working trees out of version control.
