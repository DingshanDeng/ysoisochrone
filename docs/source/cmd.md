# Color-magnitude diagrams (experimental)

```{warning}
Experimental (v1.3.0 beta). The functions on this page may change. They are for plotting only:
the Bayesian mass and age inference still uses Teff and L.
```

`ysoisochrone` can plot your targets on a color-magnitude diagram (CMD), with isochrones and
mass tracks built from the model magnitudes.

## How it works

Every evolutionary model is stored as a grid of log Teff and log L on a regular age–mass grid
(the `.mat` matrix, see {doc}`models`). For models that also publish magnitudes, the
magnitudes are interpolated onto **the same age–mass grid** and saved in a separate
*photometry* `.mat`. The existing matrix files do not change.

| Key | Content |
|---|---|
| `mass` | 1D mass axis [Msun], same as the matrix |
| `log_age` | 1D log10(age/yr) axis, same as the matrix |
| `mag_grid` | (n_age, n_mass, n_band) absolute magnitudes; NaN outside the tracks |
| `bands` | band names, e.g. `MKO_J`, `MKO_K`, `W1` |
| `mag_system` | e.g. `Vega` |
| `chemistry` | free-text note on the model variant |

## Which models have photometry

No built-in model has a photometry grid yet. The ATMO 2020 substellar tracks (Phillips et al.
2020; MKO, WISE and IRAC magnitudes) will be the first. Until then you can build a photometry
grid from your own tracks (below). The models with built-in photometry are listed in
`ysoisochrone.registry.PHOTOMETRY_FILES`.

## Build a photometry grid from your own tracks

You need, for every track point, the mass [Msun], log10(age/yr), Teff [K], log L/Lsun and the
absolute magnitudes. Build the usual matrix and the photometry grid from the same points so
that they share the grid axes:

```python
from ysoisochrone import utils

# data_points: (N, 4) array of [mass, log_age, Teff, logL]; mags: (N, n_band) array
masses_i, log_age_i, logtlogl, _, _ = utils.create_meshgrid(data_points, max_mass=0.075)
mag_grid = utils.create_photometry_grid(data_points[:, 0], data_points[:, 1], mags,
                                        masses_i, log_age_i)

utils.save_as_mat(masses_i, log_age_i, logtlogl, 'my_matrix.mat')
utils.save_photometry_mat(masses_i, log_age_i, mag_grid, ['MKO_J', 'MKO_K'],
                          'my_photometry.mat', mag_system='Vega')
```

Missing magnitudes (NaN) in `mags` are ignored band by band. If your model files use a
placeholder such as 0 or 99 for missing magnitudes, set those to NaN first.

## Plot a CMD

```python
import pandas as pd
from ysoisochrone import isochrone, plotting

iso = isochrone.Isochrone()
iso.set_tracks('customize', load_file='my_matrix.mat')
iso.load_photometry(load_file='my_photometry.mat')   # built-in models: iso.load_photometry()

df_phot = pd.DataFrame({
    'Source':   ['BD-1'],
    'MKO_J':    [13.6], 'e_MKO_J': [0.05],
    'MKO_K':    [12.6], 'e_MKO_K': [0.05],
    'dist_pc':  [140.0], 'e_dist_pc': [5.0],
})

ax = plotting.plot_cm_diagram(iso, color=('MKO_J', 'MKO_K'), mag='MKO_K', df_phot=df_phot)
```

### `df_phot` columns

| Column | Required | Meaning |
|---|---|---|
| `Source` | yes | target name |
| `<band>` | yes, for each band used | apparent magnitude, named exactly as in `iso.mag_bands` |
| `e_<band>` | no | magnitude uncertainty |
| `dist_pc` (+ `e_dist_pc`) | no | distance [pc] and its uncertainty |
| `dist_mod` (+ `e_dist_mod`) | no | distance modulus; use instead of `dist_pc`, not both |
| `A_<band>` | no | extinction in that band [mag] |

The y-axis shows absolute magnitude, M = m − 5 log10(d / 10 pc) − A. Without a distance column
the magnitudes are taken as absolute. The color is (m₁ − A₁) − (m₂ − A₂). Uncertainties add in
quadrature; the distance uncertainty enters only the y-axis.
`utils.apparent_to_absolute_mag(m, dist_pc=..., dist_mod=..., A=...)` does the same conversion
on its own.
