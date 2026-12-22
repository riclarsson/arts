"""The specular (mirror) part of the surface of scalar DISORT.

1. The method of images: an atmosphere above a perfect mirror has the radiance of
   the atmosphere and its mirror image below it, without a surface.
2. The boundary condition of a partial mirror at any angle:
   I_up(mu) = R(mu) I_down(-mu) + (1 - R(mu)) B, with B beneath the surface.
3. On the streams, a mirror is a diffuse reflection that is a delta function in direction.
   DISORT must give the same with either, also together with a diffuse part and
   coupled to a subsurface.

All have scattering layers with sources, delta-M scaling, and radiation from above
that depends on the azimuth, so that all Fourier modes are used.
"""

import numpy as np
from pyarts3 import arts

NQUAD, NMODES, NLEG = 8, 4, 16
N = NQUAD // 2
nodes, weights = np.polynomial.legendre.leggauss(N)
MU, W = (nodes + 1) / 2, weights / 2  # Double Gauss, the streams of DISORT

TAU = np.array([0.3, 0.8, 1.7])
OMEGA = np.array([0.4, 0.95, 0.7])
G = np.array([0.7, 0.5, 0.0])
SOURCE = np.array([[1.0, 0.5], [1.3, -0.2], [0.4, 0.3]])  # Constant and linear in optical depth
FROM_ABOVE = np.array([0.5, 0.3, -0.2, 0.1])[:, None] * (1.0 + MU[None, :])
BENEATH = np.pad(np.full((1, N), 2.0), ((0, NMODES - 1), (0, 0)))
PHI = [0.0, 1.0, 2.5]
USER_MU = np.array([0.05, 0.4, 0.77, 1.0])


def mirror(reflectance):
    return arts.disort.SurfaceReflection(np.zeros((0, len(reflectance), N)), np.zeros((0, len(reflectance))),
                                          specular=reflectance)


def delta(reflectance):
    """The Fourier modes of the diffuse reflection of each stream into that of the same cosine"""
    kernel = np.array([np.diag(reflectance / ((2 if m == 0 else 1) * W * MU)) for m in range(NMODES)])
    return arts.disort.SurfaceReflection(kernel, np.zeros((NMODES, N)))


def solve(tau=TAU, omega=OMEGA, g=G, source=SOURCE, below=BENEATH, surface=None, above=FROM_ABOVE):
    moments = g[:, None]**np.arange(NLEG)[None, :]
    return arts.cppdisort(tau, omega, NQUAD, moments, 1.0, 0.0, 0.0, NFourier=NMODES, b_pos=below, b_neg=above,
                          f_arr=g**NQUAD, surface=surface, s_poly_coeffs=source)


# %% 1. The method of images

# The layers of the image are in reverse order
total = TAU[-1]
image = np.stack([SOURCE[::-1, 0] + 2 * total * SOURCE[::-1, 1], -SOURCE[::-1, 1]], axis=1)
doubled = solve(np.concatenate([TAU, 2 * total - np.array([0.0, *TAU[:-1]])[::-1]]),
                np.concatenate([OMEGA, OMEGA[::-1]]), np.concatenate([G, G[::-1]]),
                np.concatenate([SOURCE, image]), below=FROM_ABOVE)
perfect = solve(surface=mirror(np.ones(N)))

depths = [0.1, 0.8, 1.2, total]
user_mu = np.concatenate([USER_MU, -USER_MU])
np.testing.assert_allclose(perfect.u(depths, PHI), doubled.u(depths, PHI), rtol=1e-10)
np.testing.assert_allclose(perfect.u_user(user_mu, depths, PHI, mirror(np.ones(len(user_mu)))),
                           doubled.u_user(user_mu, depths, PHI), rtol=1e-10)
np.testing.assert_allclose(perfect.flux([total])[0], perfect.flux([total])[1], rtol=1e-12)  # All is reflected

# %% 2. The boundary condition of a partial mirror


def reflectance(mu):
    return 0.1 + 0.8 * (1 - np.abs(mu))**2


partial = solve(surface=mirror(reflectance(MU)))
up = np.asarray(partial.u_user(USER_MU, [total], PHI, mirror(reflectance(USER_MU))))
down = np.asarray(partial.u_user(-USER_MU, [total], PHI, mirror(reflectance(USER_MU))))
R = reflectance(USER_MU)[:, None, None]
np.testing.assert_allclose(up, R * down + (1 - R) * 2.0, rtol=1e-12)

# The radiance at user angles that are streams is that of the streams
streams = np.asarray(partial.u(depths, PHI))
at_streams = np.asarray(partial.u_user(np.concatenate([MU, -MU]), depths, PHI, mirror(reflectance(np.tile(MU, 2)))))
np.testing.assert_allclose(np.moveaxis(at_streams, 0, -1), streams, rtol=1e-10)

# %% 3. The mirror as a delta function

np.testing.assert_allclose(streams, solve(surface=delta(reflectance(MU))).u(depths, PHI), rtol=1e-10)

# With a diffuse part
lambertian = np.zeros((NMODES, N, N))
lambertian[0] = 0.3 * 0.6
no_beam = np.zeros((NMODES, N))
mixed = [solve(surface=arts.disort.SurfaceReflection(*surface)).u(depths, PHI) for surface in (
    (lambertian, no_beam, np.nan, 0.7 * reflectance(MU)),
    (lambertian + 0.7 * np.asarray(delta(reflectance(MU)).brdf), no_beam))]
np.testing.assert_allclose(*mixed, rtol=1e-10)
assert np.abs(np.asarray(mixed[0]) - streams).max() > 0.01

# At the interface with a subsurface
coupled = []
for surface in (mirror(reflectance(MU)), delta(reflectance(MU))):
    atmosphere, subsurface = solve(surface=surface), solve(above=np.zeros((NMODES, N)))
    result = arts.disort.couple(atmosphere, subsurface, tolerance=1e-10, max_iterations=100)
    assert result.converged
    coupled.append([atmosphere.u(depths, PHI), subsurface.u(depths, PHI)])
np.testing.assert_allclose(*coupled, rtol=1e-8)
