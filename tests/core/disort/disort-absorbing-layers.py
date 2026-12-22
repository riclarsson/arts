"""DISORT with layers that only absorb, and radiation that depends on the azimuth.

1. Beer's law for radiation from above.
2. Beer's law for the sun that a rough surface reflects, down along the beam and up
   along the line of sight.
3. A layer that only absorbs, between layers that scatter, is the limit of a layer
   that scatters very little.
"""

import numpy as np
from pyarts3 import arts

NQUAD, NMODES, NLEG = 8, 3, 8
N = NQUAD // 2
nodes, weights = np.polynomial.legendre.leggauss(N)
MU = (nodes + 1) / 2  # Double Gauss, the streams of DISORT

TAU = np.array([0.2, 0.5, 1.1])
DEPTHS = np.array([0.1, 0.2, 0.7, 1.1])
PHI = np.array([0.0, 0.8, 2.0, 4.5])
PHI0, MU0, SUN = 0.3, 0.6, 2.0

COS = np.cos(np.arange(NMODES)[:, None] * (PHI - PHI0))  # [mode, azimuth]
ATTENUATION = np.exp(-DEPTHS[:, None] / MU)  # [depth, stream]


def reflection(mu_out, mu_in, azimuth):
    """A reflection per steradian of three Fourier modes"""
    return (0.5 + 0.4 * mu_out * mu_in * np.cos(azimuth) + 0.2 * mu_in * np.cos(2 * azimuth)) / np.pi


def reflection_modes(mu_in):
    """Its Fourier modes from a direction into the streams, which are pi times the terms above [mode, stream]"""
    return np.stack([np.full(N, 0.5), 0.4 * MU * mu_in, np.full(N, 0.2 * mu_in)])


def solve(omega=np.zeros(3), sun=0.0, asymmetry=np.zeros(3), **kwargs):
    moments = asymmetry[:, None]**np.arange(NLEG)
    return arts.cppdisort(TAU, omega, NQUAD, moments, MU0, sun, PHI0, NFourier=NMODES, **kwargs)


# %% 1. Radiation from above

from_above = np.array([1.0, 0.4, 0.2])[:, None] * (1.0 + MU)
down = np.asarray(solve(b_neg=from_above).u(DEPTHS, PHI))[..., N:]
np.testing.assert_allclose(down, np.einsum("mp,mi,di->dpi", COS, from_above, ATTENUATION), rtol=0, atol=1e-12)

# %% 2. The sun that a rough surface reflects

surface = arts.disort.SurfaceReflection(np.stack([reflection_modes(m) for m in MU], axis=-1), reflection_modes(MU0), MU0)
up = np.asarray(solve(sun=SUN, surface=surface).u(DEPTHS, PHI))[..., :N]
irradiance = SUN * MU0 * np.exp(-TAU[-1] / MU0)
expected = irradiance * reflection(MU, MU0, (PHI - PHI0)[:, None]) * np.exp(-(TAU[-1] - DEPTHS[:, None, None]) / MU)
np.testing.assert_allclose(up, expected, rtol=0, atol=1e-12)

# %% 3. Between layers that scatter

fields = [np.asarray(solve(omega=np.array([0.9, omega, 0.6]), asymmetry=np.array([0.7, 0.0, 0.3]), sun=SUN,
                           b_neg=from_above, surface=surface).u(DEPTHS, PHI)) for omega in (0.0, 1e-12)]
np.testing.assert_allclose(*fields, rtol=0, atol=1e-10)
assert np.ptp(fields[0], axis=1).min() > 1e-3  # It depends on the azimuth everywhere
