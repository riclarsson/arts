from pathlib import Path

import numpy as np
import pyarts3 as pyarts


data = Path(__file__).parent
horizontal = pyarts.arts.TessemNN.from_ascii(str(data / "tessem_sav_net_H.txt"))
vertical = pyarts.arts.TessemNN.from_ascii(str(data / "tessem_sav_net_V.txt"))
model_input = [1.0e10, 0.0, 0.0, 273.14999, 0.003]

# Reference values from ARTS 2 TestTessem.
eh = np.asarray(horizontal(model_input))
ev = np.asarray(vertical(model_input))
np.testing.assert_allclose(eh, [0.395911], atol=1e-6, rtol=0)
np.testing.assert_allclose(ev, [0.374513], atol=1e-6, rtol=0)

# The reflection of the surface model.
point = pyarts.arts.SurfacePoint()
point.normal = [180.0, 0.0]
point.temperature = model_input[3]
point["wind speed"] = model_input[2]
point["salinity"] = model_input[4]


def reflectance(model, lat, lon, freq, angle):
    properties = model.get_surface_scattering_model_properties(
        point, pyarts.arts.SurfaceSpectralField(), lat, lon, [freq], [angle], [0.0], [angle], [180.0])
    return np.asarray(properties.brdf_matrix_specular)[0, 0, 0, 0, 0]


r = reflectance(pyarts.arts.TessemSurfaceScatterer(horizontal, vertical), 0.0, 0.0, 1.0e10, 0.0)
rv = 1.0 - ev[0]
rh = 1.0 - eh[0]
np.testing.assert_allclose(r[0, 0], 0.5 * (rv + rh), atol=1e-12)
np.testing.assert_allclose(r[0, 1], 0.5 * (rv - rh), atol=1e-12)

# A minimal atlas checks TELSEM ASCII parsing, grid inversion, and the 53-degree
# base-channel behavior without requiring the externally distributed atlas.
atlas = pyarts.arts.TelsemAtlas.from_ascii(str(data / "telsem_atlas.txt"), month=1)
lat, lon = atlas.coordinates(330034)
assert atlas.cell_number(lat, lon) == 330034
np.testing.assert_allclose(
    atlas.emissivity(lat, lon, 53.0, 19.35e9), [0.90, 0.80], atol=1e-12
)

r = reflectance(pyarts.arts.TelsemSurfaceScatterer(atlas), lat, lon, 19.35e9, 53.0)
np.testing.assert_allclose([r[0, 0] + r[0, 1], r[0, 0] - r[0, 1]], [0.10, 0.20], atol=1e-12)
