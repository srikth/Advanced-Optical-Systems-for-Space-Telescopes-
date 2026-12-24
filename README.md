# Advanced Optical Systems for Space Telescopes

A compact Python model of a 2.4 m Ritchey-Chrétien space telescope. It computes the two-mirror design parameters, then shows how low-order wavefront aberrations change the point spread function (PSF) and Strehl ratio.

![Strehl ratios and simulated PSFs](Screenshot%202026-12-23%20094609.png)

## What it does

- **Ritchey-Chrétien design:** secondary magnification, mirror separation, secondary radius of curvature, both conic constants, plate scale and primary f-number.
- **Obstructed pupil:** circular aperture with a central obstruction (0.33 of the radius) and four-vane spider.
- **Aberrations:** defocus, astigmatism, coma and spherical Zernike modes, with piston removed and each scaled to 0.075 waves RMS (about λ/13) on the actual pupil.
- **PSF and Strehl:** Fraunhofer diffraction via zero-padded FFT, with the exact Strehl ratio compared against the Maréchal approximation.

## Run it

```bash
pip install numpy matplotlib
python main.py
```

The script prints the design table and Strehl ratios, saves `space_telescope_psf.png` and opens the plot.

## Design inputs

| Parameter | Value |
|---|---|
| Primary diameter | 2.4 m |
| Primary focal length | 5.52 m |
| System focal length | 57.6 m (f/24) |
| Focal plane behind primary vertex | 1.5 m |
| Wavelength | 550 nm |

## Results

| Design quantity | Value |
|---|---|
| Secondary magnification | 10.43 |
| Mirror separation | 4.906 m |
| Secondary radius of curvature | 1.358 m |
| Primary conic constant | -1.0023 |
| Secondary conic constant | -1.4969 |
| Plate scale | 3.581 arcsec/mm |
| Rayleigh limit (clear aperture) | 0.0577 arcsec |

| Aberration (0.075 waves RMS) | Exact Strehl | Maréchal |
|---|---|---|
| Defocus | 0.797 | 0.801 |
| Astigmatism | 0.799 | 0.801 |
| Coma | 0.799 | 0.801 |
| Spherical | 0.801 | 0.801 |

At equal RMS error, all four modes give nearly the same Strehl ratio, close to the 0.8 diffraction-limited criterion, even though their PSF shapes differ clearly.

PSF images are shown on a logarithmic scale spanning five orders of magnitude.

## Limitations

- On-axis, monochromatic, scalar diffraction only; no field-dependent ray tracing.
- Aberrations are applied one at a time.
- Zernike modes are defined for a full circular pupil and only rescaled for the obstructed one, so they are not strictly orthogonal on it. Residual tilt is not removed.
