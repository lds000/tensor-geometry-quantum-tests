"""Finite-window Weyl displacements on a periodic Fourier grid, hbar = c = 1.

The Fourier calculation approximates the continuum solution. Compact support
is imposed only on the initial bump, never on the propagated packet.
"""

import numpy as np


RADIUS = 2.5
# Rows are eigenstates for +x, -x, +y, -y, +z, -z respectively.
STATES = np.array([[1, 1], [1, -1], [1, 1j], [1, -1j], [1, 0], [0, 1]], complex)
STATES /= np.linalg.norm(STATES, axis=1)[:, None]


def measure(time, n=64, gaussian=False, z_speed=1.0, full=False):
    """Return signed axial velocities or, with full=True, the 3-by-3 response, plus diagnostics."""
    if time <= 0:
        raise ValueError("The time window must be positive.")
    side = 16 if gaussian else 12
    x, y, z = [(u - n // 2) * (side / n) for u in np.ogrid[:n, :n, :n]]
    r2 = x * x + y * y + z * z
    if gaussian:
        f = np.exp(-r2 / 2)
    else:
        # A smooth asymmetric, anisotropic bump with a phase gradient.
        s = r2 / RADIUS**2
        bump = np.zeros_like(s)
        inside = s < 1
        bump[inside] = np.exp(-4 * s[inside] / (1 - s[inside]))
        f = bump * np.exp(
            0.7 * x - 1.2 * x * x - 0.25 * y * y + 1j * (0.4 * y + 1.6 * z)
        )

    f /= np.sqrt(np.sum(abs(f) ** 2))
    coords = (x, y, z)
    density = abs(f) ** 2
    initial = [np.sum(u * density) for u in coords]
    edge = np.maximum(np.maximum(abs(x), abs(y)), abs(z)) >= side / 2 - 0.25

    # Exact per-mode exponential of px sigma_x + py sigma_y + z_speed pz sigma_z.
    # Two propagated basis spinors suffice for all six input states.
    k = 2 * np.pi * np.fft.fftfreq(n, side / n)
    px, py, pz = k[:, None, None], k[None, :, None], z_speed * k[None, None, :]
    phase = time * np.sqrt(px**2 + py**2 + pz**2)
    spectrum = np.fft.fftn(f)
    scalar = spectrum * np.cos(phase)
    vector = -1j * time * np.sinc(phase / np.pi) * spectrum
    uu = np.fft.ifftn(scalar + pz * vector)
    dd = np.fft.ifftn(scalar - pz * vector)
    ud = np.fft.ifftn((px - 1j * py) * vector)
    du = np.fft.ifftn((px + 1j * py) * vector)
    del spectrum, scalar, vector, phase, f, r2

    signed, norms, tails = [], [], []
    for i, (a, b) in enumerate(STATES):
        density = abs(a * uu + b * ud) ** 2 + abs(a * du + b * dd) ** 2
        delta = np.array([(u * density).sum() for u in coords]) - initial
        signed.append((-1) ** i * delta / time)
        norms.append(abs(density.sum() - 1))
        tails.append(density[edge].sum())
    signed = np.array(signed)
    if full:
        result = signed.reshape(3, 2, 3).mean(axis=1).T
    else:
        result = signed[np.arange(6), np.arange(6) // 2]
    return result, max(norms), max(tails)


if __name__ == "__main__":
    print(
        "Packet    N    T    vz     x pair      y pair      z pair       raw mean     scaled mean   abs error    norm err    edge mass"
    )
    for gauss, t, n, vz in [
        (False, RADIUS, 64, 1),
        (False, RADIUS, 96, 1),
        (False, 2.75, 96, 1),
        (False, RADIUS / 0.8, 96, 0.8),
        (True, 1.25, 48, 1),
    ]:
        signed, drift, tail = measure(t, n, gauss, vz)
        pairs = signed.reshape(3, 2).mean(axis=1)
        scaled = (pairs / [1, 1, vz]).mean()
        expected = (1 + 2 * np.exp(-t * t)) / 3 if gauss else 1 / 3
        print(
            f"{'Gaussian' if gauss else 'bump':8s} {n} {t:5.3f} {vz:3.1f}",
            *(f"{value:11.8f}" for value in pairs),
            f"{signed.mean():13.10f} {scaled:13.10f} {abs(scaled - expected):11.2e}"
            f" {drift:11.2e} {tail:11.2e}",
        )
