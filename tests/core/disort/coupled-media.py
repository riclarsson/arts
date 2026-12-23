"""Two DISORT models coupled at their interface.

1. Without a surface between them, two coupled columns are one column: the radiance
   is that of a single DISORT model of all the layers, thermal or with a sun.
2. Turning the sun turns the radiance on both sides of the interface.
3. All media, the surface and the radiance from above at one temperature is
   an equilibrium: the radiance is the same everywhere, for any surface.
4. The interface neither takes nor gives energy: the net flux is the same on both sides.

All have scattering layers with delta-M scaling, and 1, 2 and 4 depend on the azimuth.
"""

import numpy as np
from pyarts3 import arts

NQUAD, NMODES, NLEG = 8, 4, 16
N = NQUAD // 2
nodes, weights = np.polynomial.legendre.leggauss(N)
MU = (nodes + 1) / 2  # Double Gauss, the streams of DISORT

TAU = np.array([0.3, 0.8, 1.7])  # The optical depths of the atmosphere
OMEGA = np.array([0.4, 0.95, 0.7])
G = np.array([0.7, 0.5, 0.0])
SOURCE = np.array([[1.0, 0.5], [1.3, -0.2], [0.4, 0.3]])  # Constant and linear in optical depth

SUB_TAU = np.array([0.5, 2.5])  # The same of the subsurface
SUB_OMEGA = np.array([0.8, 0.6])
SUB_G = np.array([0.6, 0.3])
SUB_SOURCE = np.array([[2.0, -0.3], [0.9, 0.2]])

FROM_ABOVE = np.array([0.5, 0.2, 0.1, 0.05])[:, None] * (1.0 + MU[None, :])
BENEATH = np.pad(np.full((1, N), 2.0), ((0, NMODES - 1), (0, 0)))
DARK = np.zeros((NMODES, N))
PHI = np.array([0.0, 1.0, 2.5, 4.0])
MU0 = 0.6


def column(tau, omega, g, source=None, **keys):
    keys = {"mu0": MU0, "I0": 0.0, "phi0": 0.0, "b_pos": DARK, "b_neg": DARK, "surface": None} | keys
    if source is not None:
        keys["s_poly_coeffs"] = source
    return arts.cppdisort(tau, omega, NQUAD, g[:, None]**np.arange(NLEG)[None, :], keys.pop("mu0"), keys.pop("I0"),
                          keys.pop("phi0"), NFourier=NMODES, f_arr=g**NQUAD, **keys)


def couple(atmosphere, subsurface, **keys):
    result = arts.disort.couple(atmosphere, subsurface, **{"tolerance": 1e-12, "max_iterations": 500} | keys)
    assert result.converged
    return atmosphere, subsurface


total, sub_total = TAU[-1], SUB_TAU[-1]
depths, sub_depths = np.array([0.0, 0.1, 0.8, 1.2, total]), np.array([0.0, 0.2, 0.5, 1.4, sub_total])


def assert_is_one_column(atmosphere, subsurface, one):
    scale = np.abs(np.asarray(one.u([total], PHI))).max()
    for model, at, first in ((atmosphere, depths, 0.0), (subsurface, sub_depths, total)):
        np.testing.assert_allclose(model.u(at, PHI), one.u(np.minimum(first + at, total + sub_total), PHI),
                                   atol=1e-9 * scale, rtol=0)


stack = (np.concatenate([TAU, total + SUB_TAU]), np.concatenate([OMEGA, SUB_OMEGA]), np.concatenate([G, SUB_G]))

# %% 1. Two coupled columns are one column

# Thermal sources.  Those of the subsurface are polynomials of the optical depth from its top.
stacked_source = np.concatenate([
    SOURCE, np.stack([SUB_SOURCE[:, 0] - total * SUB_SOURCE[:, 1], SUB_SOURCE[:, 1]], axis=1)])
one = column(*stack, stacked_source, b_pos=BENEATH, b_neg=FROM_ABOVE)
for relaxation in (1.0, 0.5):
    assert_is_one_column(*couple(column(TAU, OMEGA, G, SOURCE, b_neg=FROM_ABOVE),
                                 column(SUB_TAU, SUB_OMEGA, SUB_G, SUB_SOURCE, b_pos=BENEATH),
                                 relaxation=relaxation), one)

# Only a sun.  Its direct beam at the top of the subsurface is an input.
SUN, AZIMUTH = 1000.0, 0.7
thickness = np.sum((1 - OMEGA * G**NQUAD) * np.diff(TAU, prepend=0.0))  # Delta-M scaled
beam = {"I0": SUN, "phi0": AZIMUTH}
sub_beam = {"I0": SUN * np.exp(-thickness / MU0), "phi0": AZIMUTH}
assert_is_one_column(*couple(column(TAU, OMEGA, G, **beam), column(SUB_TAU, SUB_OMEGA, SUB_G, **sub_beam)),
                     column(*stack, **beam))

# %% 2. Turning the sun

lambertian = arts.disort.SurfaceReflection(np.full((1, N, N), 0.3), np.full((1, N), 0.3), MU0)
turned = [couple(column(TAU, OMEGA, G, I0=SUN, phi0=azimuth, surface=lambertian),
                 column(SUB_TAU, SUB_OMEGA, SUB_G)) for azimuth in (0.0, AZIMUTH)]
for model, turned_model in zip(*turned):
    field = np.asarray(model.u([0.0, 0.5], PHI))
    np.testing.assert_allclose(turned_model.u([0.0, 0.5], PHI + AZIMUTH), field, atol=1e-9 * field.max(), rtol=0)
    assert np.ptp(field, axis=1).max() > 1e-3 * field.max()  # It depends on the azimuth

# %% 3. Equilibrium


def surface(albedo, reflectance):
    """A Lambertian surface and a mirror"""
    return arts.disort.SurfaceReflection(np.full((1, N, N), albedo), np.zeros((1, N)), specular=reflectance)


mirror = 0.1 + 0.8 * (1 - MU)**2
surfaces = None, surface(0.3, 0.0 * mirror), surface(0.0, mirror), surface(0.2, 0.7 * mirror)

B = 3.0
same = np.pad(np.full((1, N), B), ((0, NMODES - 1), (0, 0)))
for reflection in surfaces:
    media = couple(column(TAU, OMEGA, G, np.full((3, 1), B), b_neg=same, surface=reflection),
                   column(SUB_TAU, SUB_OMEGA, SUB_G, np.full((2, 1), B), b_pos=same))
    for model, at in zip(media, (depths, sub_depths)):
        np.testing.assert_allclose(model.u(at, PHI), B, rtol=1e-9)

# %% 4. The net flux through the interface

for reflection in surfaces:
    atmosphere, subsurface = couple(
        column(TAU, OMEGA, G, SOURCE, b_neg=FROM_ABOVE, surface=reflection),
        column(SUB_TAU, SUB_OMEGA, SUB_G, SUB_SOURCE, b_pos=BENEATH))
    above, beneath = np.asarray(atmosphere.flux([total]))[:2, 0], np.asarray(subsurface.flux([0.0]))[:2, 0]
    np.testing.assert_allclose(above[1] - above[0], beneath[1] - beneath[0], atol=1e-9 * above[0], rtol=0)
