"""Gaussian packet in the free Dirac model, with width, speed and hbar set to 1."""

import numpy as np
from scipy.integrate import quad_vec


def spectral(time, mu):
    """Radial prediction for scalar or array times. Use np.inf for infinite time."""
    t = np.asarray(time, dtype=float)
    if np.any((t < 0) | np.isnan(t)) or not np.isfinite(mu):
        raise ValueError("Use nonnegative times and a finite mass parameter.")
    finite = np.isfinite(t)
    window = np.where(finite, t, 0)

    def integrand(k):
        energy = np.hypot(k, mu)
        ratio = (k / energy) ** 2 if energy else 1.0
        # NumPy uses sinc(x) = sin(pi*x)/(pi*x). The oscillatory term
        # tends to zero for almost every k in the infinite-window limit.
        oscillation = finite * np.sinc(2 * energy * window / np.pi)
        density = 4 * k * k * np.exp(-k * k) / np.sqrt(np.pi)
        return density * (ratio + (3 - ratio) * oscillation) / 3

    value, _, info = quad_vec(
        integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12, full_output=True
    )
    if not info.success:
        raise ArithmeticError(info.message)
    return float(value) if t.ndim == 0 else value


def endpoint(time, mu, n=48):
    """Direct z displacement/T with norm and edge diagnostics on a periodic cube."""
    if not (np.isfinite(time) and time > 0):
        raise ValueError("Use a finite positive exposure.")
    side = 16
    dx = side / n
    x, y, z = [(u - n // 2) * dx for u in np.ogrid[:n, :n, :n]]
    f = np.exp(-(x * x + y * y + z * z) / 2)
    f /= np.sqrt(np.sum(f**2))
    initial_z = np.sum(z * f**2)
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    px, py, pz = k[:, None, None], k[None, :, None], k[None, None, :]
    energy = np.sqrt(px**2 + py**2 + pz**2 + mu**2)

    # For the input |tau_z=+, spin_z=+>, H times the spinor equals
    # (pz, px+i*py, mu, 0). Since H^2 = E^2 I, the fourth component stays zero.
    modes = np.fft.fftn(f)
    factor = -1j * time * np.sinc(energy * time / np.pi) * modes
    fields = (
        np.cos(energy * time) * modes + pz * factor,
        (px + 1j * py) * factor,
        mu * factor,
    )
    density = sum(abs(np.fft.ifftn(u)) ** 2 for u in fields)
    edge = np.maximum(np.maximum(abs(x), abs(y)), abs(z)) >= side / 2 - 0.5
    velocity = (np.sum(z * density) - initial_z) / time
    return velocity, abs(density.sum() - 1), density[edge].sum()


if __name__ == "__main__":
    T = 1.25
    print("T = 1.25, 48^3 modes, side 16")
    print(
        "mu  displacement/T    radial integral    abs error    norm err    edge mass   infinite window"
    )
    for mass in (0, 1):
        measured, drift, edge = endpoint(T, mass)
        expected, limit = spectral([T, np.inf], mass)
        print(
            f"{mass:2d}  {measured:14.11f}  {expected:16.11f} "
            f"{abs(measured - expected):11.2e} {drift:11.2e} {edge:11.2e} {limit:16.11f}"
        )
