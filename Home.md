# Code

`stellar_feedback_support` builds the stellar feedback tables that
[`arepo_solas`](https://github.com/mnickolas1/arepo_solas) reads at start-up. It takes published
stellar evolutionary tracks, model atmospheres, and supernova (SN) ejecta, reduces them to the
quantities the feedback model needs on a $(Z, m, a)$ grid, and writes them out as a single HDF5
file. A fourth, independent script turns a published grain model and the photoionisation
cross-section fits into the band-averaged opacity arrays compiled into the radiative transfer
module.

Nothing here runs during a simulation. The pipeline is run once per table set, and its output is
what `StarTablesFile` points at.

**Contents**

- [Pipeline](#pipeline)
- [Requirements](#requirements)
- [Input layout](#input-layout)
- [Build_Tables.py](#build_tablespy)
- [Interpolation.py](#interpolationpy)
- [Hdf5.py](#hdf5py)
- [Band_opacities.py](#band_opacitiespy)
- [Running it](#running-it)
- [Grids and conventions](#grids-and-conventions)
- [Gotchas](#gotchas)

---

## Pipeline

```mermaid
graph TD
    PAR["PARSEC v2.0 tracks<br/>Winds/all_tracks/**/*.TAB"] --> BT
    EJ["PARSEC ejecta<br/>Supernovae/all_ejecta/*_winds_ejecta.dat<br/>and *_total_ejecta.dat"] --> BT
    OB["TLUSTY grids<br/>Radiation/OSTAR2002, Radiation/BSTAR2006"] --> BT
    K9["ATLAS9 / CDBS<br/>Radiation/ATLAS9/**/ck*.fits"] --> BT

    BT["Build_Tables.py"] --> WR["Winds_Radiation/<br/>wind tracks + per-model band fluxes"]
    BT --> FB["Feedback/<br/>Ejecta_*.dat"]

    WR --> IN["Interpolation.py"]
    IN --> FIN["Final/*_rad.TAB<br/>tracks with 16 flux columns"]

    FIN --> H5["Hdf5.py"]
    FB --> H5
    H5 --> OUT["star_feedback_tables.hdf5<br/>StarTablesFile in arepo_solas"]

    DR["Draine_dust.txt"] --> BO["Band_opacities.py"]
    BO --> CARR["C arrays pasted into<br/>arepo_solas/src/stars/star_radiation.c"]
```

The three table scripts run in order — `Build_Tables.py`, `Interpolation.py`, `Hdf5.py` — each
reading what the previous one wrote. `Band_opacities.py` is independent of them and is only rerun
when the grain model, the cross sections, or the band edges change.

---

## Requirements

Python 3 with `numpy`, `scipy`, `h5py` and `astropy` (the last only for reading the ATLAS9 FITS
files).

The grain model is committed as `Draine_dust.txt`. The stellar data is not in the repository and
has to be fetched from the sources below and arranged as in [Input layout](#input-layout):

| Input | Source |
|---|---|
| Stellar evolutionary tracks and SN ejecta | PARSEC v2.0 (Nguyen et al. 2022; Costa et al. 2025) |
| Hot model atmospheres | OSTAR2002 and BSTAR2006, computed with TLUSTY (Lanz & Hubeny 2003, 2007) |
| Cool model atmospheres | ATLAS9 in the CDBS `ck*.fits` distribution (Castelli & Kurucz 2003) |
| Grain model | The Draine (2003) renormalisation of Weingartner & Draine (2001), committed as `Draine_dust.txt` |

---

## Input layout

Every script takes its paths from constants at the top of the file; there is no command line. Run
them from a directory holding:

```
Winds/all_tracks/**/*.TAB                     PARSEC tracks
Supernovae/all_ejecta/**/*_winds_ejecta.dat   cumulative wind yields
Supernovae/all_ejecta/**/*_total_ejecta.dat   total yields, same stem
Radiation/OSTAR2002/**/*.flux, *.13           TLUSTY, hot
Radiation/BSTAR2006/**/*.flux                 TLUSTY, cooler
Radiation/ATLAS9/**/ck*.fits                  ATLAS9 / CDBS
Draine_dust.txt                               committed here, for Band_opacities.py
```

The scripts create `Winds_Radiation/`, `Feedback/` and `Final/` themselves.

---

## Build_Tables.py

Reduces each raw input to one small plain-text file. Four blocks run in sequence.

### Winds

Each PARSEC `.TAB` track is read past its three header lines, and these columns are kept:

| Column | Quantity |
|---|---|
| 0 | initial mass |
| 1 | age (yr) |
| 4 | $\log_{10} T_{\rm eff}$ |
| 5 | radius (cm) |
| 15 | central hydrogen abundance |
| 28 | mass-loss rate ($M_\odot$ yr<sup>-1</sup>) |
| 29, 30 | surface $X$ and $Y$, from which $Z_s = 1 - X_s - Y_s$ |
| 56 | nuclear luminosity |

Duplicate ages are dropped, keeping first occurrences, and the track is cut at the zero-age main
sequence: the first row where nuclear burning is active ($L_{\rm nuc} \ge 1$) and the central
hydrogen abundance has fallen below 99 % of its maximum. Tracks with no such row are skipped with a
message.

A wind velocity is then assigned along the track. All transitions use a logistic `smooth_step`, so
the predicted wind momentum has no discontinuities:

| Regime | Behaviour |
|---|---|
| $2 \le M_i/M_\odot \le 10$ | 100 km s<sup>-1</sup> falling to 10 km s<sup>-1</sup> as the central hydrogen is exhausted, keyed on $-\log_{10} X_{\rm H,cen}$ about 10 with width 0.5 |
| $M_i > 10\,M_\odot$ | 20 km s<sup>-1</sup> rising to 1000 km s<sup>-1</sup> across $\log_{10}T_{\rm eff} = 4.0$ with width 0.05 dex |
| Wolf–Rayet, $X_s < 0.3$ | the massive-star value is doubled, reaching 2000 km s<sup>-1</sup>, over a width of 0.02 in $X_s$ |

The result is written to `Winds_Radiation/` with nine columns —
`M, Age, Radius, log T, Mdot, X, Y, Z, vwind` — keeping the input filename, with the Fortran
exponents in `Z1D-06` and `Z1D-11` rewritten as `Z1e-6` and `Z1e-11`.

### Radiation

Each model atmosphere is integrated into the eight bands and written as a one-line `.flux` file of
sixteen numbers: per band, $4\pi\!\int\! F_\nu\,{\rm d}\nu$ and $4\pi\!\int\! F_\nu/(h\nu)\,{\rm
d}\nu$, by trapezoid on the model's own frequency grid after sorting and de-duplication.

| Grid | Handling |
|---|---|
| OSTAR2002 | `.flux` and `.13` files; Fortran `D`/`d` exponents and bare `+nn`/`-nn` suffixes rewritten by regex; output name prefixed `O` |
| BSTAR2006 | as above; filenames already start with `B` and are kept |
| ATLAS9 | `ck<mh>_<Teff>.fits` read with `astropy`; every `g…` column is one model; $F_\lambda$ converted to $F_\nu$ and divided by $4\pi$ to match the TLUSTY Eddington-flux convention; models above 15 000 K dropped, since TLUSTY covers that range; written as `K<Zkey><Teff>g<100 \log g>v2.flux` |

### Supernovae

For each pair of ejecta files the SN contribution is the difference, element by element, between the
total and the cumulative wind yield. Those are summed into a total, hydrogen, helium (`HE3` + `HE4`)
and metals (everything else), with the bookkeeping columns `Min`, `Mfin`, `M_HE`, `M_CO`, `Mrem`,
`Mbar`, `SNT` excluded.

`SNT` classifies the final fate: `CCSN`, `PPISN` and `PISN` explode, `FSN` and `DBH` do not. The
script warns, without stopping, when an exploding type carries no ejecta, a failing type carries
some, or an unrecognised type appears.

PARSEC tabulates ejecta from $14\,M_\odot$ up, so rows for 8, 9, 10, 11 and 12 $M_\odot$ are
prepended by scaling the $14\,M_\odot$ ejecta linearly in initial mass,
$m_{\rm ej}(M_i) = (M_i/14\,M_\odot)\,m_{\rm ej}(14\,M_\odot)$, applied to the total and to each of
the three components. A missing $14\,M_\odot$ row is a hard error. Output goes to
`Feedback/Ejecta_*.dat` with five columns: initial mass, total, H, He and metal ejecta mass.

---

## Interpolation.py

Puts a radiation flux on every point of every evolutionary track, so that the wind and radiative
output come from the same row of the same table.

**The grid.** Every `.flux` file in `Winds_Radiation/` contributes one point. Its coordinates
$(\log Z, \log T_{\rm eff}, \log g)$ are parsed out of the filename — `<grid><Zkey><Teff>g<100 \log
g>v<vturb>.flux` — with the metallicity letter mapped through `metallicity_map` and multiplied by
$Z_\odot = 0.0169$. Models that land on the same three coordinates, such as the TLUSTY models that
differ only in microturbulent velocity, are averaged into one point.

**Interpolation.** `RadiationInterpolator` triangulates the points with `scipy.spatial.Delaunay`
and interpolates barycentrically inside the convex hull. Queries outside the hull take the nearest
grid point from a `cKDTree` rather than an extrapolation.

**The handover.** `BlendedRadiationInterpolator` holds two separate triangulations, one for the
TLUSTY grids (`O`, `B`) and one for ATLAS9 (`K`), so no ATLAS9 point ever enters a TLUSTY simplex or
the other way round. TLUSTY takes priority wherever it is defined. Below its coolest model the
weight

$$
w(u) = u^2(3 - 2u), \qquad u = \mathrm{clip}\!\left(\frac{\log_{10}T - (\log_{10}15\,000 - \Delta)}{\Delta},\ 0,\ 1\right),
\qquad \Delta = 0.18\ \mathrm{dex}
$$

carries the fluxes from TLUSTY to ATLAS9, reaching zero around 9 900 K, by which point the ionising
output is negligible. The weight has vanishing derivative at both ends, so a star crossing the seam
as it evolves sees a continuous and differentiable ionising output rather than a step to zero.

Inside the window the TLUSTY query is clamped to the seam temperature, which freezes its spectrum;
before mixing, that spectrum is rescaled to the bolometric output of the local ATLAS9 model, so the
blend changes the *shape* of the spectrum only and not the total energy budget.

**Output.** $\log g$ is computed from the mass and radius already in the track, the sixteen flux
columns are appended, and the result is written to `Final/<name>_rad.TAB` (pass `overwrite=True` to
`run_all_parsec` to write the tracks in place instead).

---

## Hdf5.py

Packs the finished tracks and ejecta into the single file the simulation reads.

Tracks are taken from `Final/*.TAB` and ejecta from `Feedback/*.dat`. Mass and metallicity are
parsed from each filename and the file is skipped unless both land on the allowed grids. A track
that does not have exactly $9 + 2\times 8 = 25$ columns is a hard error naming the file.

**Validation.** `validate_stellar_table` checks each table before it is written and raises a
`UserWarning` listing everything it found — it does not stop the build:

| Check | Range |
|---|---|
| Finite, non-negative | all mapped columns |
| Age | $0$ to $10^{10}$ yr, strictly increasing |
| Radius | $10^{10}$ to $10^{16}$ cm |
| $\log_{10}T$ | 2 to 6 |
| Mass-loss rate | 0 to 1 $M_\odot$ yr<sup>-1</sup> |
| $X$, $Y$, $Z$ and the SN fractions | 0 to 1, each triplet summing to 1 (SN fractions may also be all zero) |
| Wind velocity | 10 to 2000 km s<sup>-1</sup> |
| SN ejecta mass | 0 to 500 $M_\odot$ |

**Layout.** Quantities spanning many orders of magnitude are stored as base-10 logarithms, through a
`safe_log10` that floors at $10^{-90}$ so that zeros, and the tiny negatives left by the flux
integration, do not become `-inf` or `NaN`.

```
/                      attrs: Z_COUNT, M_COUNT
  LOGZ_VALUES          log10 of the 13 metallicities
  LOGM_VALUES          log10 of the 32 masses
  Z=<z>/M=<mmm>/       attrs: logZ, logM
    Age                yr
    FractionalAge      Age / Age[-1]
    logRadius
    logTemperature     already logarithmic in the track
    logMassLossRate
    X, Y, Z            surface mass fractions
    logWindVelocity
    logEnergy          [N][8]
    logPhotons         [N][8]
    SN_MassLoss        scalar
    SN_X, SN_Y, SN_Z   scalars, fractions of SN_MassLoss
```

The ejecta masses are converted to fractions of the total before being written, and a group is
created for *every* allowed mass at each metallicity: masses below $8\,M_\odot$, and any mass absent
from the ejecta file, get four zeros rather than no datasets, so the reader never has to test for
their presence.

---

## Band_opacities.py

Generates the band-averaged opacity arrays that are compiled into
`arepo_solas/src/stars/star_radiation.c`. It prints C to standard output; the arrays are pasted into
the source.

**Dust.** `Draine_dust.txt` is the published Draine (2003) table for the Milky Way $R_V = 3.1$
carbonaceous-silicate model, which runs long-to-short wavelength and carries
$\lambda$, albedo, $\langle\cos\rangle$, $C_{\rm ext}/{\rm H}$, $K_{\rm abs}$,
$\langle\cos^2\rangle$. The loader keeps the first four columns, drops prose and any row that breaks
the monotonic wavelength ordering (reporting which), and reverses the table. Three opacities are
formed from it, and the distinction between them is what the three dust-related arrays encode:

| Opacity | Expression | Meaning |
|---|---|---|
| transport | $C_{\rm ext}(1 - \varpi\langle g\rangle)$ | momentum delivered, forward scattering discounted |
| attenuation | $C_{\rm ext}(1 - \varpi\max(\langle g\rangle, 0))$ | what leaves the beam |
| absorption | $C_{\rm ext}(1 - \varpi)$ | what actually heats the grains |

**Gas.** Photoionisation cross sections come from the Verner et al. (1996) fit for H I, He I and
He II, and from the Yan et al. (1998, 2001) piecewise fit for H<sub>2</sub>, with branches at 15.4,
18, 30 and 85 eV. Each is zero below its threshold. As the comments in the file note, the
H<sub>2</sub> fit is the *total* ionisation cross section, so above 18.08 eV it includes dissociative
ionisation; using it for GRACKLE's `k29` attributes all of that to the H<sub>2</sub><sup>+</sup>
channel and overestimates H<sub>2</sub><sup>+</sup> production.

**Averaging.** Every absorber is averaged over each band against a $4\times10^4$ K Planck spectrum,
separately with an energy weight and a photon-number weight. The integration grid is 6 000
logarithmically spaced points per band, with the ends set just inside the band edges and every
ionisation threshold and H<sub>2</sub> branch boundary inserted and straddled at $\pm 10^{-12}$, so
that no kink is integrated across. Swapping `source_sed` for a per-age spectral energy distribution
is the one change needed to weight by something more realistic.

**Output.** Seven arrays, indexed by the band names of `star_radiation.h`:

| Array | Content |
|---|---|
| `Kappa_E`, `Kappa_N` | attenuation opacity per gram of gas, energy- and photon-weighted |
| `AbsorbedFraction` | absorption / attenuation, the share of attenuated energy that heats grains |
| `MomentumFraction` | transport / attenuation, the momentum correction for backward scattering |
| `ReradiatedFraction` | as `AbsorbedFraction`, less the photoelectric efficiency $\epsilon_{\rm pe} = 0.05$ in the UV and LW bands |
| `Sigma_E`, `Sigma_N` | `[WAVEBANDS][N_ION_SPECIES]` cross sections for H I, H<sub>2</sub>, He I, He II |

It also prints the Rosseland mean of the transport opacity at dust temperatures of 20, 50, 100 and
300 K — the flux mean in the diffusion limit, which is the opacity to use for $\tau_{\rm IR}$ in the
$(1 + \tau_{\rm IR})$ trapping boost.

---

## Running it

From the directory holding the input tree:

```bash
python Build_Tables.py
```

```bash
python Interpolation.py
```

```bash
python Hdf5.py
```

That leaves `star_feedback_tables.hdf5` in the working directory; point `StarTablesFile` at it.

The opacity arrays are regenerated separately, and the output pasted into `star_radiation.c`:

```bash
python Band_opacities.py > band_tables.c
```

---

## Grids and conventions

**Masses** (32): 2–12 in steps of 1, 14–30 in steps of 2, then 35, 40, 50, 60, 70, 80, 85, 90, 95,
100, 110, 120 $M_\odot$.

**Metallicities** (13): $10^{-11}$, $10^{-6}$, $10^{-4}$, 0.001, 0.002, 0.004, 0.006, 0.008, 0.01,
0.014, 0.017, 0.02, 0.03.

**Bands** (8), matching `star_radiation.h`: infrared (below 1 eV), optical (1–6), ultraviolet
(6–11.2), Lyman–Werner (11.2–13.6), and the H I (13.6–15.4), H<sub>2</sub> (15.4–24.6), He I
(24.6–54.4) and He II (above 54.4) ionising bands. `Band_opacities.py` has to integrate rather than
take limits, so it closes the two open ends at 0.1 eV and 1 000 eV.

**Metallicity letters.** Atmosphere filenames carry a letter for the composition, which both
`Build_Tables.py` and `Interpolation.py` map to a multiple of solar:

| Letter | $Z/Z_\odot$ | | Letter | $Z/Z_\odot$ |
|---|---|---|---|---|
| `A` | $10^{+0.5}$ | | `S` | 0.2 |
| `B` | $10^{+0.2}$ | | `T` | 0.1 |
| `C` | 2 | | `V` | 1/30 |
| `D` | $10^{-0.5}$ | | `W` | 1/50 |
| `E` | $10^{-1.5}$ | | `X` | 1/100 |
| `F` | $10^{-2.5}$ | | `Y` | 1/1000 |
| `G` | 1 | | `Z` | $10^{-10}$ |
| `L` | 0.5 | | | |

ATLAS9 files arrive with a `p05`/`m10`-style tag instead and are mapped onto the same letters on
read.

---

## Gotchas

- **The grain table loses two rows on read.** The published Draine table repeats two wavelengths
  around 0.0795 um, which break its monotonic ordering; the loader drops them and says so. That is
  expected, not a sign of a damaged file.
- **Paths are hardcoded.** All four scripts take their input and output directories from constants
  at the top of the file, and must be run from the directory that holds the input tree.
- **The scripts are order-dependent and do not check that.** `Interpolation.py` reads what
  `Build_Tables.py` wrote and `Hdf5.py` reads what `Interpolation.py` wrote; running them out of
  order, or against a half-built tree, gives a column-count error naming the file.
- **Validation warns, it does not stop.** A failed check in `Hdf5.py` raises a `UserWarning` and the
  table is still written. Read the output.
- **The 8–12 $M_\odot$ ejecta are extrapolated**, not computed, from the $14\,M_\odot$ model.
- **Band changes touch three places.** The band edges live in `Build_Tables.py`, `Band_opacities.py`
  and `star_radiation.h`; change one and the column-count guards in `Interpolation.py` and
  `Hdf5.py` will catch the mismatch, but only after the integration has been redone.
