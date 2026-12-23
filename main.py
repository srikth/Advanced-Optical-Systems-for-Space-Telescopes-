
import numpy as np
import matplotlib.pyplot as plt

ARCSEC = 180 / np.pi * 3600
N, PAD = 256, 8                      # pupil pixels, zero-padding factor


def ritchey_chretien(d_primary, f1, f_system, back_focus):
    """back_focus: distance of the focal plane behind the primary vertex (m)."""
    m = f_system / f1
    beta = back_focus / f1
    p = (f1 + back_focus) / (m + 1)  # secondary to prime focus
    return {
        "Secondary magnification": m,
        "Mirror separation (m)": f1 - p,
        "Secondary radius of curvature (m)": 2 * m * p / (m - 1),
        "Primary conic constant": -1 - 2 * (1 + beta) / (m**2 * (m - beta)),
        "Secondary conic constant": -((m + 1) / (m - 1))**2
            - 2 * m * (m + 1) / ((m - beta) * (m - 1)**3),
        "Plate scale (arcsec/mm)": ARCSEC / (f_system * 1000),
        "Primary f-number": f1 / d_primary,
    }


def pupil(obstruction=0.33, vane=0.012):
    """Return aperture mask and normalised polar coordinates."""
    c = (np.arange(N) - N / 2 + 0.5) / (N / 2)
    x, y = np.meshgrid(c, c)
    r, theta = np.hypot(x, y), np.arctan2(y, x)
    mask = (r <= 1) & (r >= obstruction)
    mask &= (np.abs(x) > vane) & (np.abs(y) > vane)
    return mask, r, theta


def aberrations(r, t):
    """Zernike modes, unit RMS on a full circular pupil."""
    return {
        "Defocus": np.sqrt(3) * (2 * r**2 - 1),
        "Astigmatism": np.sqrt(6) * r**2 * np.cos(2 * t),
        "Coma": np.sqrt(8) * (3 * r**3 - 2 * r) * np.cos(t),
        "Spherical": np.sqrt(5) * (6 * r**4 - 6 * r**2 + 1),
    }


def psf(mask, wfe_waves):
    field = mask * np.exp(2j * np.pi * wfe_waves)
    image = np.fft.fftshift(np.fft.fft2(field, s=(N * PAD, N * PAD)))
    return np.abs(image)**2 / mask.sum()**2      # perfect peak = 1


def main():
    d, wavelength = 2.4, 550e-9
    print("--- Ritchey-Chretien design ---")
    for name, value in ritchey_chretien(d, 5.52, 57.6, 1.5).items():
        print(f"{name:35s} {value:.4f}")
    print(f"\nDiffraction limit (Rayleigh, clear aperture): "
          f"{1.22 * wavelength / d * ARCSEC:.4f} arcsec")

    mask, r, t = pupil()
    rms = 0.075                                  # waves, about lambda/13
    print(f"\n--- Strehl ratio at {rms} waves RMS ---")
    print(f"{'Aberration':14s}{'Exact':>8s}{'Marechal':>10s}")
    cases = {"Perfect": np.zeros_like(r)}
    for name, mode in aberrations(r, t).items():
        w = mode - mode[mask].mean()
        w *= rms / w[mask].std()                 # exact RMS on this pupil
        cases[name] = w
        strehl = np.abs(np.exp(2j * np.pi * w[mask]).mean())**2
        print(f"{name:14s}{strehl:8.3f}{np.exp(-(2 * np.pi * rms)**2):10.3f}")

    half = 80
    centre = N * PAD // 2
    extent_as = half / PAD * wavelength / d * ARCSEC
    fig, axes = plt.subplots(1, len(cases), figsize=(18, 4))
    for ax, (name, w) in zip(axes, cases.items()):
        img = psf(mask, w)[centre - half:centre + half, centre - half:centre + half]
        ax.imshow(np.log10(img + 1e-6), cmap="inferno", vmin=-5, vmax=0,
                  extent=[-extent_as, extent_as] * 2, origin="lower")
        ax.set(title=name, xlabel="arcsec")
    fig.tight_layout()
    fig.savefig("space_telescope_psf.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
