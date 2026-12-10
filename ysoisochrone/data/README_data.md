# README for Data Matrix

Here are the collection of prepared matrix for out of box usage. These data matrix serve as a archive of the existing stellar evolutionay tracks. 

If you use any of the matrix we provided here, please still refer to the original publication. Please also refer to the original publication for updated tracks.

If you find the tracks provided here cannot meet your need, please also download the tracks from their original website and also modify the data matrix using the function to build your own matrix (see tutorial for more details).

**Current version archived here:**

2025/11/18; Dingshan Deng and Luigi Zallio.

**PARSEC v2.0 (updated 2026 for ysoisochrone v1.2.0):**

`PARSECv2p0_AgeMassGrid_YSO_builtin_matrix.mat` is now built from the PARSEC v2.0 **2025**
release (`PARSECv2.0_ROT_2025`, non-rotating, Z=0.014; Nguyen et al. 2025). The previous
grid, built from the 2022 archive, is retained as
`PARSECv2p0_2022_AgeMassGrid_YSO_builtin_matrix.mat` and is reachable via
`set_tracks('parsec_v2p0_2022')` for reproducing results from ysoisochrone < 1.2.0. For
questions about the tracks, contact the PARSEC team (https://stev.oapd.inaf.it/PARSEC/).


**ATMO 2020 (added in ysoisochrone v1.3.0 beta):**

`ATMO2020_AgeMassGrid_YSO_builtin_matrix.mat` is built from the ATMO 2020 substellar
evolutionary tracks (Phillips et al. 2020, A&A 637, A38;
https://perso.ens-lyon.fr/isabelle.baraffe/ATMO2020/), CEQ chemistry (Teff and L are the same
for the NEQ_weak and NEQ_strong versions). It covers 0.0005-0.075 Msun and log age 6.0-9.0
(1 Myr-1 Gyr) on the standard 0.01 dex grid (`Isochrone.prepare_atmo2020_tracks`, built with
scipy 1.16). Phillips et al. state that the model atmospheres are validated for Teff < 2000 K.
Reachable via `set_tracks('ATMO2020')`.

*Beta status:* the ATMO 2020 authors ask to be contacted before the models are used in
publications. Redistribution of this derived matrix is pending their confirmation; until
then it ships on the beta branch only.


**Baraffe et al. (2015) grid rebuilt (ysoisochrone v1.3.0):**

`Baraffe_AgeMassGrid_YSO_builtin_matrix.mat` is now built track by track
(`utils.create_meshgrid_trackwise`, also used by `Isochrone.prepare_baraffe_tracks`). Each BHAC15
track is first interpolated in log age; then, at each age, the tracks are interpolated in log mass.
The axes are unchanged: 0.01-1.41 Msun and log age 5.70-8.70 (0.5-500 Myr), with 0.01 dex steps.

Earlier versions interpolated all track points together (`scipy.interpolate.griddata`). BHAC15 has
only a few tracks below 0.03 Msun (0.01, 0.015, 0.02, 0.03), and there the old grid had spikes along
the tracks. For example, the largest jump in log L between neighbouring ages along 0.015 Msun drops
from 0.77 dex to 0.02 dex. Above 0.1 Msun the two grids agree to within 0.003 dex in log Teff.

The new grid is also NaN wherever the tracks have ended. In particular, below 0.04 Msun, ages past
the end of the lower track are no longer filled (log age 7.6-8.7, Teff about 1200-1900 K). These cells
used to be filled by interpolating towards the last point of a track that had ended.
