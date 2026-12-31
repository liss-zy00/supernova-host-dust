# Supernovas and the dust of their galaxies

**Can the dust and the stars of a galaxy, seen by the SPHEREx space telescope, make type Ia supernovas better rulers of distance? In 548 supernovas we find no gain. Once the mass and the local colour of the galaxy are known, SPHEREx explains about 1.5 % of the scatter that is left, compatible with zero, and at most about 8 %.**

![Main result](figures/supernovas.png)

Type Ia supernovas all shine with nearly the same brightness, so they are used to measure distances in the universe. Some scatter remains, and part of it depends on the galaxy where the star exploded. Astronomers already correct for the mass and the colour of the galaxy. SPHEREx now gives infrared spectra of the whole sky, with two extra clues: a band of small dust grains (PAH, at 3.3 µm), strong where stars are forming, and infrared colours that change with the age of the stars. This project tests whether they help.

## Findings

| Measure of the galaxy | ZTF, discovery (332) | ZTF, confirmation (216) | Pantheon+ (239) | 95 % limit, ZTF all |
|---|---|---|---|---|
| PAH strength | +0.001 ± 0.013 | +0.038 ± 0.014 | +0.012 ± 0.014 | 0.033 |
| PAH per stellar mass | −0.022 ± 0.012 | +0.006 ± 0.011 | +0.008 ± 0.013 | 0.026 |
| Colour 1.6 / 0.9 µm | +0.019 ± 0.013 | +0.009 ± 0.014 | +0.004 ± 0.014 | 0.032 |
| Colour 3.3 / 2.2 µm | +0.011 ± 0.012 | +0.016 ± 0.011 | +0.014 ± 0.014 | 0.030 |

*Change in brightness, in magnitudes, for one standard deviation of each measure.*

- **The main test fails.** The four measures together give p = 0.12 in the discovery sample, where we had asked for p < 0.01. The same correction applied to the confirmation sample does not improve it.
- **Distances do not get better.** With all 548 supernovas, the scatter in cross-validation changes by 0.0002 mag, which is nothing. In Pantheon+, a separate set, p = 0.86.
- **The test would see a useful effect.** A fake effect of 0.07 mag is found at least 98 % of the time, one of 0.05 mag 69 to 89 %, and one of 0.03 mag only 8 to 19 %. So effects of up to about 0.03 mag are still possible.
- **Hints that do not count as a discovery.** In the confirmation sample alone, the PAH strength gives p = 0.005 and the four measures together p = 0.04. The discovery sample shows no effect of PAH strength, and Pantheon+ does not confirm it (p = 0.39). The colour 3.3 / 2.2 µm has the same sign in the three samples (ZTF all: +0.014 ± 0.008, p = 0.10). It is worth a look in a larger sample.
- **SPHEREx sees mostly what was already known.** Without mass and colour in the model, it does reduce the scatter, by 0.004 mag.
- **A second check**, with separate code and a robust fit, agrees: p = 0.105 for the four measures together, and a machine-learning model (random forest) finds nothing.

## Find what you need

| You want | Go to |
|---|---|
| SPHEREx measures of 902 ZTF host galaxies | [`results/galaxies_ztf.csv`](results/galaxies_ztf.csv) |
| The same for 274 Pantheon+ host galaxies | [`results/galaxies_pantheon.csv`](results/galaxies_pantheon.csv) |
| The effect of each measure in each sample | [`results/effects_mag_per_sd.csv`](results/effects_mag_per_sd.csv) |
| All tests and variations | [`results/tests.csv`](results/tests.csv) |
| How often a fake effect is found | [`results/fake_signals.csv`](results/fake_signals.csv) |

`passed_cuts` = 1 marks the galaxies good enough for the tests. The other rows are too faint or have a star in front: use with care.

## How it works

1. **Supernovas:** 902 from ZTF DR2, with redshift between 0.02 and 0.06. They were split at random, 60 % for discovery and 40 % for confirmation.
2. **Galaxies:** a small cutout of the SPHEREx DR1 all-sky cube for each one. 551 pass the quality cuts, and 548 stay after removing three outliers.
3. **Base model:** the usual light-curve correction, plus the mass and the local colour of the galaxy.
4. **Test:** does adding the four SPHEREx measures improve it? The significance comes from shuffling the measures 2,000 times among similar galaxies.

The measures, the tests and the threshold were written down before any distance was computed. Two quality cuts were relaxed after that, still before seeing the distances.

## Reproduce

Download the tables of light curves, whole galaxies and local environments (`snia_data.csv`, `globalhost_data.csv`, `localhost_data.csv`) from the [ZTF SN Ia DR2 page](https://ztfcosmo.in2p3.fr/download/data), and `Pantheon+SH0ES.dat` from the [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) (save it as `pantheon.dat`). Put the four files in `data/`.

```bash
pip install numpy scipy pandas astropy astropy-healpix requests matplotlib scikit-learn
python code/s1_sample.py
python code/s2_cutouts.py sample.csv cutouts 1000                         # about 1.4 GB, one request at a time
python code/s3_stars.py sample.csv stars.csv
python code/s4_spectra.py cutouts sample.csv spectra stars.csv
python code/s5_measures.py spectra sample.csv measures.csv
python code/s6_pantheon_sample.py
python code/s2_cutouts.py sample_pantheon.csv cutouts_pantheon 1000       # about 0.4 GB
python code/s3_stars.py sample_pantheon.csv stars_pantheon.csv
python code/s4_spectra.py cutouts_pantheon sample_pantheon.csv spectra_pantheon stars_pantheon.csv
python code/s5_measures.py spectra_pantheon sample_pantheon.csv measures_pantheon.csv
python code/s7_tests.py discovery
python code/s7_tests.py all
python code/s8_confirm.py
python code/s9_pantheon.py
python code/s10_summary.py
python code/figure.py
python code/second_check.py
```

`synthetic_check.py` and `wavelength_check.py` are extra tests of the method. Some names in the code are in Portuguese: `erro` error, `estrela` star, `borda` edge, `sobra` leftover.

## What was known before

- [Ginolin et al.](https://arxiv.org/abs/2605.06799) study the effect of mass and local colour in the same ZTF supernovas, without SPHEREx.
- The [TITAN survey](https://arxiv.org/abs/2611.13195) measures supernova galaxies from the ultraviolet to the mid-infrared. Its [study of ages](https://arxiv.org/abs/2604.16597) finds no large effect of age beyond the mass, which points the same way as our result.
- The [Dark Energy Survey](https://arxiv.org/abs/2206.06928) links the brightness of supernovas to dust in their galaxies, with other data.
- [Zhang et al.](https://arxiv.org/abs/2503.21876) predicted how well SPHEREx can measure PAH in galaxies.

We searched arXiv, Zenodo, GitHub and the web on 31 December 2026 and did not find an earlier study that joins SPHEREx and the correction of type Ia supernovas.

## Limits

- Independent work, not peer reviewed.
- **39 % of the galaxies were left out**, most of them too faint or behind a star of the Milky Way. Most are small, so the result holds for galaxies of medium and high mass.
- A SPHEREx pixel covers 5 to 15 kpc at these distances. The exact place of the explosion was tested only in 131 nearby supernovas (p = 0.27).
- We do not measure ages in years. The colours mix age, metals and dust.
- For Pantheon+, the galaxies come from the 2MASS catalogue, which misses small ones, and the base model has only the mass.
- The limit of 8 % comes from resampling, which tends to exaggerate a little.
- This says nothing about dark energy.

## Cite and reuse

See [`CITATION.cff`](CITATION.cff). Please also cite the data: ZTF SN Ia DR2 ([Rigault et al. 2025](https://doi.org/10.1051/0004-6361/202450388)), Pantheon+ ([Brout et al. 2022](https://doi.org/10.3847/1538-4357/ac8e04)) and SPHEREx DR1, from [IRSA](https://irsa.ipac.caltech.edu/Missions/spherex.html). The ZTF and Pantheon+ tables are not copied here. Code under the [MIT licence](LICENSE).
