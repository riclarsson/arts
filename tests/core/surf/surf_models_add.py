"""The methods that add a surface scattering model together with the values of its parameters

1. The values are stored by the name of the model and the parameter, and the type
   of the data tells which of the two surface fields it is for.
2. The models reflect as their own formulas do for the same values.
3. Adding a model again replaces it and its values, and one of another name leaves
   the first one alone.
4. All parameters have to be given.
"""

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts

LAT, LON = 12.0, -7.0
FREQS = np.array([20e9, 50e9, 90e9])
ZA_IN, ZA_OUT, AZ = 35.0, 50.0, 40.0


def field2(function):
    lats, lons = np.array([-20.0, 30.0]), np.array([-40.0, 10.0])
    return arts.GeodeticField2(
        data=function(lats[:, None], lons[None, :]), grid_names=["latitude", "longitude"], grids=[lats, lons])


def field3(function):
    freqs = np.array([10e9, 100e9])
    return arts.SpectralGeodeticField3(
        data=function(freqs)[:, None, None],
        grid_names=["frequency", "latitude", "longitude"],
        grids=[freqs, [0.0], [0.0]])


def workspace():
    ws = pyarts.Workspace()
    ws.surf_fieldPlanet(option="Earth")
    return ws


def properties(ws, za_in, za_out, az):
    """The properties of the models for radiation that comes in at za_in and is reflected to za_out [deg]"""
    return ws.surf_models.get_surface_scattering_model_properties(
        ws.surf_field(LAT, LON), ws.surf_spectral_field, LAT, LON, FREQS, [za_in], [180.0 + az], [za_out], [0.0])


def names(ws):
    """The names of the properties in the two surface fields"""
    grey = {str(key) for key in ws.surf_field(LAT, LON).keys()} - {"h", "t"}
    return grey, {str(key) for key in ws.surf_spectral_field(FREQS, LAT, LON).keys()}


def fails(function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except (RuntimeError, TypeError):
        return True
    return False


# %% 1. Every type of data

ws = workspace()
ws.surf_modelsAddCoxMunk(
    name="ocean",
    wind_speed=field2(lambda lat, lon: 5.0 + 0.1 * lat - 0.05 * lon),
    refractive_index=field3(lambda freq: 6.0 - 2e-11 * freq),
    refractive_index_imag=2)

assert names(ws) == ({"ocean wind speed", "ocean refractive index imag"}, {"ocean refractive index"})
point = ws.surf_field(LAT, LON)
np.testing.assert_allclose(point["ocean wind speed"], 5.0 + 0.1 * LAT - 0.05 * LON, rtol=1e-12)
assert point["ocean refractive index imag"] == 2.0
np.testing.assert_allclose(
    ws.surf_spectral_field(FREQS, LAT, LON)["ocean refractive index"], 6.0 - 2e-11 * FREQS, rtol=1e-12)

# %% 2. The diffuse models, against their formulas for the intensity

BRDFS = {
    "CoxMunk": (arts.CoxMunkSurfaceScatterer, dict(wind_speed=8.0, refractive_index=1.3, refractive_index_imag=0.2)),
    "Hapke": (arts.HapkeSurfaceScatterer, dict(opposition_amplitude=0.7, opposition_width=0.09, single_scat_albedo=0.6)),
    "RPV": (arts.RPVSurfaceScatterer, dict(rho0=0.12, kappa=0.75, asymmetry=-0.2, hotspot=0.3)),
    "RossLi": (arts.RossLiSurfaceScatterer, dict(isotropic=0.2, volumetric=0.08, geometric=0.03, hotspot_angle=1.7)),
}

mu_in, mu_out = np.cos(np.deg2rad([ZA_IN, ZA_OUT]))
for name, (model, values) in BRDFS.items():
    ws = workspace()
    getattr(ws, f"surf_modelsAdd{name}")(name="x", **values)
    assert isinstance(ws.surf_models["x"], model)
    assert names(ws) == ({f"x {key.replace('_', ' ')}" for key in values}, set())

    if name == "CoxMunk":  # Its formula has a complex refractive index
        values = dict(wind_speed=8.0, refractive_index=1.3 + 0.2j)
    formula = np.asarray(model.brdf(mu_out, mu_in, np.deg2rad(AZ), **values))
    formula = formula if formula.ndim == 0 else formula[0, 0]

    # The BRDF of the models is that per steradian times pi
    result = np.array(properties(ws, ZA_IN, ZA_OUT, AZ).brdf_matrix_diffuse)[:, 0, 0, 0, 0, 0, 0]
    np.testing.assert_allclose(result, np.full(3, np.pi * formula), rtol=1e-9, err_msg=name)

ws = workspace()
ws.surf_modelsAddLambertian(name="x", reflectivity=field3(lambda freq: 1e-11 * freq))
emissivity = np.array(properties(ws, ZA_IN, ZA_OUT, AZ).emissivity_vector_diffuse)[:, 0, 0, 0, 0]
np.testing.assert_allclose(emissivity, 1.0 - 1e-11 * FREQS, rtol=1e-12)

# The mirrors, from the emissivity of the vertical and the horizontal polarization
ws = workspace()
ws.surf_modelsAddFlatScalar(name="x", reflectivity=0.25)
emissivity = np.array(properties(ws, ZA_OUT, ZA_OUT, 0.0).emissivity_vector_specular)[:, 0, 0, :, 0]
np.testing.assert_allclose(emissivity, [[0.75, 0.0, 0.0, 0.0]] * 3, atol=1e-12)

ws = workspace()
ws.surf_modelsAddFresnel(name="x", refractive_index=5.0, refractive_index_imag=2.7)
n = 5.0 + 2.7j
root = np.sqrt(n**2 - 1.0 + mu_out**2)
vertical = abs((n**2 * mu_out - root) / (n**2 * mu_out + root))**2
horizontal = abs((mu_out - root) / (mu_out + root))**2
emissivity = np.array(properties(ws, ZA_OUT, ZA_OUT, 0.0).emissivity_vector_specular)[:, 0, 0, :, 0]
np.testing.assert_allclose(emissivity[:, 0] + emissivity[:, 1], 1.0 - vertical, rtol=1e-12)
np.testing.assert_allclose(emissivity[:, 0] - emissivity[:, 1], 1.0 - horizontal, rtol=1e-12)

# %% 3. Again, and another one of the same kind

ws = workspace()
ws.surf_modelsAddLambertian(name="snow", reflectivity=0.8)
ws.surf_modelsAddLambertian(name="grass", reflectivity=0.2)
assert len(ws.surf_models) == 2
assert names(ws) == ({"snow reflectivity", "grass reflectivity"}, set())

ws.surf_modelsAddLambertian(name="snow", reflectivity=field3(lambda freq: 1e-11 * freq))
assert len(ws.surf_models) == 2
assert names(ws) == ({"grass reflectivity"}, {"snow reflectivity"}), "The new value is only in its own field"
assert ws.surf_field(LAT, LON)["grass reflectivity"] == 0.2

ws.surf_field["grass reflectivity"] = 0.3  # What is set afterwards decides
ws.surf_field["grass"] = 1.0
emissivity = np.array(properties(ws, ZA_IN, ZA_OUT, AZ).emissivity_vector_diffuse)[:, 0, 0, 0, 0]
np.testing.assert_allclose(emissivity, 0.7, rtol=1e-12)

# %% 4. Nothing is filled in

assert fails(ws.surf_modelsAddLambertian, name="sand")
assert fails(ws.surf_modelsAddLambertian, reflectivity=0.3)
assert fails(ws.surf_modelsAddCoxMunk, name="sea", wind_speed=7.0, refractive_index=5.0)
assert fails(ws.surf_modelsAddLambertian, name="sand", reflectivity="sand reflectivity")
assert "sand" not in ws.surf_models and "sea" not in ws.surf_models
