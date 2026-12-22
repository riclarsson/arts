"""The specular surface models through both routes that ARTS has to them.

A surface that reflects as a mirror can be given by *spectral_surf_refl_agenda*
or as a model in *surf_models*.

1. Both give the same radiance and the same Jacobian by the surface properties
   that they read, on flat and on tilted ground, and straight above ground that is
   almost flat.
2. The emissivity of the empirical models is what their networks and atlas give.
3. An ocean and a land model are mixed by masks, each used only where it is defined.
"""

from pathlib import Path

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts
data = Path(__file__).parent

T_SURF = 285.0
FREQS = [19.35e9, 85.5e9]

neth = arts.TessemNN.from_ascii(str(data / "tessem_sav_net_H.txt"))
netv = arts.TessemNN.from_ascii(str(data / "tessem_sav_net_V.txt"))
atlas = arts.TelsemAtlas.from_ascii(str(data / "telsem_atlas.txt"), month=1)
LAND = atlas.coordinates(330034)
OCEAN = (10.0, 20.0)
assert not atlas.contains(atlas.cell_number(*OCEAN))

# Name of the agenda option, model that reads the same properties, and position
MODELS = {
    "FlatScalar": (arts.FlatScalarSurfaceScatterer("flat scalar reflectance"), OCEAN),
    "FlatRealFresnel": (arts.FresnelSurfaceScatterer("scalar refractive index"), OCEAN),
    "Tessem": (arts.TessemSurfaceScatterer(neth, netv), OCEAN),
    "Telsem": (arts.TelsemSurfaceScatterer(atlas), LAND),
}

# The surface properties that the models read, and their perturbations where they are used
TARGETS = {"wind speed": 0.1, "salinity": 1e-4, "flat scalar reflectance": 0.1, "scalar refractive index": 0.1}


def workspace(position, los, slope_north=0.0, slope_east=0.0):
    """A surface without an atmosphere above it, and with the given slopes [deg]"""
    lat, lon = position

    ws = pyarts.Workspace()
    ws.freq_grid = FREQS
    ws.abs_species = []
    ws.abs_bands = {}
    ws.spectral_propmat_agendaAuto()
    ws.atm_fieldInit(toa=100e3)
    ws.suns = []

    ws.surf_fieldEarth()
    ws.surf_field["t"] = T_SURF
    ws.surf_field["wind speed"] = 7.0
    ws.surf_field["salinity"] = 0.035
    ws.surf_field["flat scalar reflectance"] = 0.3
    ws.surf_field["scalar refractive index"] = 3.0

    offset = 111320.0 * np.array([-1.0, 0.0, 1.0])  # metres per degree
    north = np.tan(np.deg2rad(slope_north)) * offset
    east = np.tan(np.deg2rad(slope_east)) * offset * np.cos(np.deg2rad(lat))
    ws.surf_field["h"] = arts.GeodeticField2(
        name="h",
        grid_names=["Latitude", "Longitude"],
        grids=[[lat - 1.0, lat, lat + 1.0], [lon - 1.0, lon, lon + 1.0]],
        data=north[:, None] + east[None, :],
    )

    ws.measurement_sensorsInit()
    ws.jac_targetsInit()
    ws.jac_targetsAddSurface(target="t", d=0.1)
    for target, d in TARGETS.items():
        ws.jac_targetsAddSurface(target=target, d=d)
    ws.jac_targetsFinalize()

    ws.ray_point.pos = [0.0, lat, lon]
    ws.ray_point.los = los

    ws.ray_path_obs_agendaSetGeometric()
    ws.spectral_rad_obs_agendaSet(option="PathAndRadiance")
    ws.spectral_rad_path_agendaSet(option="Emission")
    ws.spectral_rad_incoming_agendaSet(option="Emission")
    ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
    ws.spectral_rad_surf_agendaSet(option="Blackbody")
    ws.spectral_rad_closed_surf_agendaSet(option="Blackbody")
    return ws


def by_reflectance(ws, name):
    if name == "Tessem":
        ws.tessem_neth, ws.tessem_netv = neth, netv
    if name == "Telsem":
        ws.telsem_atlas = atlas
    ws.spectral_surf_refl_agendaSet(option=name)
    ws.spectral_radSurfaceReflectance()
    return np.array(ws.spectral_rad), np.array(ws.spectral_rad_jac)


def by_model(ws, name):
    ws.surf_field[arts.SurfacePropertyTag(name)] = 1.0
    ws.surf_models = arts.MapOfSurfaceScatteringModel()
    ws.surf_models.add(name, MODELS[name][0])
    ws.spectral_radSurfaceScatteringInit()
    ws.spectral_radSurfaceScatteringSpecular()
    return np.array(ws.spectral_rad), np.array(ws.spectral_rad_jac)


# %% 1. The two routes

for name, (_, position) in MODELS.items():
    for los, slopes in (([30.0, 40.0], (0.0, 0.0)), ([30.0, 40.0], (15.0, 0.0)), ([30.0, 40.0], (-10.0, 12.0)),
                        ([0.0, 0.0], (0.0, 0.0)), ([0.0, 0.0], (0.001, -0.0005))):
        reflectance, reflectance_jac = by_reflectance(workspace(position, los, *slopes), name)
        model, model_jac = by_model(workspace(position, los, *slopes), name)

        assert np.all(reflectance[:, 0] > 0.0)
        np.testing.assert_allclose(
            model, reflectance, rtol=0, atol=1e-12 * reflectance.max(),
            err_msg=f"{name} differs between the routes into {los} on the slopes {slopes}")

        for i, target in enumerate(["t", *TARGETS]):
            np.testing.assert_allclose(
                model_jac[:, i], reflectance_jac[:, i], rtol=0, atol=1e-11 * np.abs(reflectance_jac[:, i]).max(),
                err_msg=f"{name}: the Jacobian by {target} differs between the routes on the slopes {slopes}")

# %% 2. The emissivity of the empirical models, at the incidence angle of a flat surface

angle = 53.0
point = arts.SurfacePoint()
point.normal = [180.0, 0.0]
point.temperature = T_SURF
point["wind speed"] = 7.0
point["salinity"] = 0.035

emissivities = {
    "Tessem": [[net([f, angle, 7.0, T_SURF, 0.035])[0] for net in (netv, neth)] for f in FREQS],
    "Telsem": [atlas.emissivity(*LAND, angle, f) for f in FREQS],
}

for name, expected in emissivities.items():
    model, position = MODELS[name]
    props = model.get_surface_scattering_model_properties(
        point, arts.SurfaceSpectralField(), *position, FREQS, [180.0 - angle], [220.0], [angle], [40.0])
    emissivity = np.array(props.emissivity_vector_specular)[:, 0, 0]

    # What the surface emits into each polarization, from unpolarized blackbody radiation
    vertical = emissivity[:, 0, 0] + emissivity[:, 1, 0]
    horizontal = emissivity[:, 0, 0] - emissivity[:, 1, 0]
    np.testing.assert_allclose(np.transpose([vertical, horizontal]), expected, rtol=1e-12, err_msg=name)

# %% 3. Land and ocean, where the atlas has no ocean

for position, name in ((LAND, "Telsem"), (OCEAN, "Tessem")):
    ws = workspace(position, [30.0, 40.0])
    ws.surf_models = arts.MapOfSurfaceScatteringModel()
    ws.surf_models.add("ocean", MODELS["Tessem"][0])
    ws.surf_models.add("land", MODELS["Telsem"][0])
    ws.surf_field["ocean"] = lambda lat, lon: 1.0 * (lat > 5.0)
    ws.surf_field["land"] = lambda lat, lon: 1.0 * (lat <= 5.0)
    ws.spectral_radSurfaceScatteringInit()
    ws.spectral_radSurfaceScatteringSpecular()

    np.testing.assert_array_equal(
        np.array(ws.spectral_rad), by_model(workspace(position, [30.0, 40.0]), name)[0])
