"""Reading the surface properties that the surface scattering models need from files

1. The properties that the models name are read, and the type of the data tells
   which of the two surface fields they are for.
2. The last statement decides: a file replaces what is set before it is read, and
   what is set afterwards replaces the file.
3. A property without a file is left as it is.  The models refuse to work without
   it, and so they do if it is in both fields.
"""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts

LAT, LON = 12.0, -7.0
FREQS = np.array([20e9, 50e9, 90e9])


def linear(lat, lon):
    return 5.0 + 0.1 * lat - 0.05 * lon


def index(freq):
    return 6.0 - 2e-11 * freq


def field2(function):
    lats, lons = np.array([-20.0, 0.0, 30.0]), np.array([-40.0, 10.0])
    return arts.GeodeticField2(
        data=function(lats[:, None], lons[None, :]), grid_names=["latitude", "longitude"], grids=[lats, lons])


def field3(function):
    freqs = np.array([10e9, 100e9])
    return arts.SpectralGeodeticField3(
        data=function(freqs)[:, None, None],
        grid_names=["frequency", "latitude", "longitude"],
        grids=[freqs, [0.0], [0.0]])


def properties(ws):
    """The properties of the models at the position, for one pair of directions"""
    return ws.surf_models.get_surface_scattering_model_properties(
        ws.surf_field(LAT, LON), ws.surf_spectral_field, LAT, LON, FREQS, [120.0], [0.0], [60.0], [180.0])


def fails(function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except RuntimeError:
        return True
    return False


def keys(ws):
    return {str(key) for key in ws.surf_field(LAT, LON).keys()}


ws = pyarts.Workspace()
ws.surf_fieldPlanet(option="Earth")
ws.surf_models["ocean"] = arts.CoxMunkSurfaceScatterer("wind speed", "water index")
ws.surf_models["snow"] = arts.LambertianSurfaceScatterer("snow albedo")
ws.surf_models["forest"] = arts.LambertianSurfaceScatterer("forest albedo")

with TemporaryDirectory() as directory:
    base = directory + "/"

    def write(name, data):
        data.savexml(f"{base}{name}.xml")

    assert fails(ws.surf_fieldRead, basename=base), "There are no files at all"

    # %% 1. All the types of data

    write("t", field2(lambda lat, lon: 280.0 + linear(lat, lon)))
    write("h", arts.Numeric(1500.0))
    write("wind speed", field2(linear))
    write("water index", field3(index))
    write("snow albedo", arts.SurfaceSpectralData(field3(lambda freq: 1e-11 * freq)))
    albedo = arts.SurfaceData(field2(lambda lat, lon: 0.01 * linear(lat, lon)))
    albedo.lat_upp = "Nearest"
    write("forest albedo", albedo)
    write("salinity", arts.Numeric(0.035))  # No model reads it

    ws.surf_fieldRead(basename=base)

    point = ws.surf_field(LAT, LON)
    np.testing.assert_allclose(point.temperature, 280.0 + linear(LAT, LON), rtol=1e-12)
    assert point.elevation == 1500.0, "The file replaces the elevation of the planet"
    np.testing.assert_allclose(point["wind speed"], linear(LAT, LON), rtol=1e-12)
    np.testing.assert_allclose(point["forest albedo"], 0.01 * linear(LAT, LON), rtol=1e-12)
    np.testing.assert_allclose(  # With the extrapolation of the file
        ws.surf_field["forest albedo"](80.0, LON), 0.01 * linear(30.0, LON), rtol=1e-12)
    assert keys(ws) == {"h", "t", "wind speed", "forest albedo"}

    spectral = ws.surf_spectral_field(FREQS, LAT, LON)
    np.testing.assert_allclose(spectral["water index"], index(FREQS), rtol=1e-12)
    np.testing.assert_allclose(spectral["snow albedo"], 1e-11 * FREQS, rtol=1e-12)
    assert len(spectral.keys()) == 2

    # The models find them: a Lambertian surface emits what it does not reflect
    for name, reflected in (("snow", 1e-11 * FREQS), ("forest", 0.01 * linear(LAT, LON))):
        ws.surf_field[name] = 1.0
        emissivity = np.array(properties(ws).emissivity_vector_diffuse)[:, 0, 0, 0, 0]
        np.testing.assert_allclose(emissivity, 1.0 - reflected + np.zeros(3), rtol=1e-12, err_msg=name)
        ws.surf_field[name] = 0.0

    # %% 2. The last statement decides, also for which of the fields has the property

    ws.surf_field["wind speed"] = 3.0
    assert ws.surf_field(LAT, LON)["wind speed"] == 3.0
    ws.surf_fieldRead(basename=base)
    np.testing.assert_allclose(ws.surf_field(LAT, LON)["wind speed"], linear(LAT, LON), rtol=1e-12)

    write("wind speed", field3(lambda freq: 1e-10 * freq))
    write("water index", arts.Numeric(5.0))
    ws.surf_fieldRead(basename=base)
    assert "wind speed" not in ws.surf_field and "water index" not in ws.surf_spectral_field
    np.testing.assert_allclose(ws.surf_spectral_field(FREQS, LAT, LON)["wind speed"], 1e-10 * FREQS, rtol=1e-12)
    assert ws.surf_field(LAT, LON)["water index"] == 5.0

    # %% 3. What has no file

    ws.surf_models["lava"] = arts.LambertianSurfaceScatterer("lava albedo")
    ws.surf_field["snow"] = 1.0
    ws.surf_fieldRead(basename=base)
    properties(ws)  # Only the snow has a weight

    ws.surf_field["lava"] = 2.0
    assert fails(properties, ws), "The lava has no albedo"

    ws.surf_field["lava albedo"] = 0.1
    ws.surf_fieldRead(basename=base)
    emissivity = np.array(properties(ws).emissivity_vector_diffuse)[:, 0, 0, 0, 0]
    np.testing.assert_allclose(emissivity, 0.9, rtol=1e-12)

    ws.surf_spectral_field["lava albedo"] = 0.2
    assert fails(properties, ws), "The albedo is in both fields"

    # The temperature cannot depend on frequency, and a file must have data of the surface
    for data in (field3(index), arts.Vector([1.0, 2.0])):
        write("t", data)
        assert fails(ws.surf_fieldRead, basename=base)
