"""Weyl packet check in units hbar = c = 1 on a periodic cube of side 16.

The Fourier propagator is exact for each retained mode. Gaussian tails and
the periodic grid preclude a numerical proof of strict support propagation.
"""

import numpy as np


def check(entangled=False, z_speed=1.0, time=0.0, n=48, h=0.005):
    """Compare a measured centroid velocity with the reduced spin matrix."""
    dx = 16 / n
    x, y, z = np.ogrid[:n, :n, :n]
    x, y, z = [(u - n // 2) * dx for u in (x, y, z)]
    edge = np.maximum(np.maximum(abs(x), abs(y)), abs(z)) >= 7
    g = np.exp(-(x * x + y * y + z * z) / 2 + 1j * (0.8 * x - 0.5 * y + 0.4 * z))
    # The entangled input uses orthogonal even and odd envelopes, weights 4:1.
    if entangled:
        psi = np.array([2 * g, np.sqrt(2) * x * g])
    else:
        psi = np.array([np.sqrt(3) * g, (1 + 1j) * g / np.sqrt(2)])
    psi /= np.sqrt(np.sum(abs(psi) ** 2))  # absorb the cell volume into psi
    axes = (1, 2, 3)
    initial = np.fft.fftn(psi, axes=axes, norm="ortho")
    up, down = initial
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    px, py, pz = k[:, None, None], k[None, :, None], z_speed * k[None, None, :]
    energy = np.sqrt(px**2 + py**2 + pz**2)
    Hpsi = np.array([pz * up + (px - 1j * py) * down, (px + 1j * py) * up - pz * down])
    norm_errors, edge_masses = [], []

    def evolve(t):
        # exp(-i t H) with H^2 = energy^2 I, including the zero mode.
        modes = (
            np.cos(t * energy) * initial - 1j * t * np.sinc(t * energy / np.pi) * Hpsi
        )
        state = np.fft.ifftn(modes, axes=axes, norm="ortho")
        density = np.sum(abs(state) ** 2, axis=0)
        norm_errors.append(abs(density.sum() - 1))
        edge_masses.append(density[edge].sum())
        return state, np.array([(u * density).sum() for u in (x, y, z)])

    state = evolve(time)[0].reshape(2, -1)
    rho = state @ state.conj().T
    spin = np.array(
        [2 * rho[0, 1].real, -2 * rho[0, 1].imag, (rho[0, 0] - rho[1, 1]).real]
    )

    def velocity(step):
        return (evolve(time + step)[1] - evolve(time - step)[1]) / (2 * step)

    coarse, fine = velocity(h), velocity(h / 2)
    measured = (4 * fine - coarse) / 3  # Richardson extrapolation
    return dict(
        spin=spin,
        velocity=measured,
        coarse=coarse,
        fine=fine,
        deficit=1 - measured @ measured,
        four_det=4 * np.linalg.det(rho).real,
        norm_error=max(norm_errors),
        edge_mass=max(edge_masses),
    )


if __name__ == "__main__":
    print(
        "Input       t   z speed  |v-spin|    1-|v|^2     4det(rho)    norm err    edge mass"
    )
    for mixed, time, scale in [
        (False, 0, 1),
        (True, 0, 1),
        (True, 0.4, 1),
        (True, 0, 0.8),
    ]:
        r = check(mixed, scale, time)
        print(
            f"{'entangled' if mixed else 'product':10s} {time:3.1f}   {scale:.1f}    "
            f"{np.linalg.norm(r['velocity'] - r['spin']):9.2e}"
            f" {r['deficit']:11.8f} {r['four_det']:11.8f}"
            f" {r['norm_error']:11.1e} {r['edge_mass']:11.1e}"
        )
