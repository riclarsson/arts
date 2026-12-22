"""The specular surface models on slopes, against the reflection of electric fields.

The field of a wave is a vector in space.  A smooth surface reflects its
component across the plane of incidence and that within it, whatever the
directions that the Stokes vectors refer to.  So the matrices of the models can
be checked with the fields of some polarized waves, for slopes in any direction.

1. A perfect mirror turns the field E into -E + 2 (n . E) n.
2. A dielectric reflects the two components with their Fresnel amplitudes.
3. What is not reflected is emitted.
4. A slope to the left of a ray and one to the right emit opposite U.
5. Ground that is almost flat reflects a vertical ray as flat ground does.
"""

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts

FREQS = [1e11]
N2 = 3.0


def direction(za, aa):
    """East, north and up of a zenith and azimuth angle [deg]"""
    za, aa = np.deg2rad(za), np.deg2rad(aa)
    return np.array([np.sin(za) * np.sin(aa), np.sin(za) * np.cos(aa), np.cos(za)])


def angles(d):
    return [np.rad2deg(np.arccos(d[2])), np.rad2deg(np.arctan2(d[0], d[1]))]


def basis(k):
    """The vertical and horizontal polarization of a ray that propagates along k"""
    h = np.cross(k, [0.0, 0.0, 1.0])
    h /= np.linalg.norm(h)
    return np.cross(h, k), h


def stokes(field, k):
    v, h = basis(k)
    ev, eh = field @ v, field @ h
    return np.array([abs(ev)**2 + abs(eh)**2, abs(ev)**2 - abs(eh)**2,
                     2 * (ev * np.conj(eh)).real, 2 * (ev * np.conj(eh)).imag])


def mirror(field, k_in, n):
    return -field + 2 * (n @ field) * n


def dielectric(field, k_in, n):
    cos1 = -k_in @ n
    cos2 = np.sqrt(1 - (1 - cos1**2) / N2**2)
    s = np.cross(k_in, n)
    s /= np.linalg.norm(s)
    p_in, p_out = np.cross(s, k_in), np.cross(s, k_in + 2 * cos1 * n)
    return ((N2 * cos1 - cos2) / (N2 * cos1 + cos2) * (field @ p_in) * p_out
            + (cos1 - N2 * cos2) / (cos1 + N2 * cos2) * (field @ s) * s)


def surface(normal):
    """A surface point, for which surface fields give the normal into the ground"""
    point = arts.SurfacePoint()
    point.normal = angles(-normal)
    point["reflectivity"] = 1.0
    point["refractive index"] = N2
    return point


def properties(model, point, los_in, los_out):
    p = model.get_surface_scattering_model_properties(
        point, arts.SurfaceSpectralField(), 0.0, 0.0, FREQS, [los_in[0]], [los_in[1]], [los_out[0]], [los_out[1]])
    return np.array(p.brdf_matrix_specular)[0, 0, 0, 0, 0], np.array(p.emissivity_vector_specular)[0, 0, 0]


models = {
    "mirror": (arts.FlatScalarSurfaceScatterer("reflectivity"), mirror),
    "dielectric": (arts.FresnelSurfaceScatterer("refractive index"), dielectric),
}

# %% 1 to 3. Random slopes and rays

rng = np.random.default_rng(0)
checked = 0
while checked < 100:
    n = direction(rng.uniform(0.0, 40.0), rng.uniform(0.0, 360.0))
    k_out = direction(rng.uniform(1.0, 85.0), rng.uniform(0.0, 360.0))
    if n @ k_out < 0.05:
        continue
    k_in = k_out - 2 * (n @ k_out) * n
    checked += 1

    for name, (model, reflect) in models.items():
        reflectance, emissivity = properties(model, surface(n), angles(-k_in), angles(k_out))

        for ev, eh in ((1, 0), (0, 1), (1, 1), (1, 1j), (0.3 - 0.4j, 0.8)):
            v, h = basis(k_in)
            field = ev * v + eh * h
            np.testing.assert_allclose(
                reflectance @ stokes(field, k_in), stokes(reflect(field, k_in, n), k_out), atol=1e-12,
                err_msg=f"{name} of normal {n} from {k_in} into {k_out}")

        np.testing.assert_allclose(reflectance + emissivity, np.eye(4), atol=1e-14)

# %% 4. A ray to the north, on ground that slopes to the west and to the east

los = [53.0, 0.0]
emitted = {}
for side, azimuth in (("west", 270.0), ("east", 90.0)):
    n = direction(20.0, azimuth)
    k = direction(*los)
    towards = 2 * (n @ k) * n - k
    emitted[side] = properties(models["dielectric"][0], surface(n), angles(towards), los)[1][:, 0]

np.testing.assert_allclose(emitted["west"], emitted["east"] * [1, 1, -1, 1], atol=1e-14)
assert abs(emitted["east"][2]) > 0.1

# %% 5. A vertical ray, for which the azimuth of the mirrored ray is 0 up to 1e-4 rad from the vertical

up = [0.0, 0.0]
for name, (model, reflect) in models.items():
    flat = properties(model, surface(direction(0.0, 0.0)), up, up)[0]
    for slope in (1e-12, 1e-8, 1e-5, 1e-3, 2.8e-3):
        for azimuth in (0.0, 45.0, 90.0, 200.0, 330.0):
            almost = properties(model, surface(direction(slope, azimuth)), up, up)[0]
            np.testing.assert_allclose(almost, flat, atol=1e-8, err_msg=f"{name}, slope {slope} deg to {azimuth}")
