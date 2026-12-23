"""The empirical surface models, TESSEM of the ocean and TELSEM of land

1. Their emissivity is what the networks and the atlas give.
2. An ocean and a land model are mixed by masks, each used only where it is
   defined.  The radiance is the emission and the reflected cosmic background.
3. A surface that is not only a mirror is refused where only the mirror is asked for.
"""

from pathlib import Path

import numpy as np
import pyarts3 as pyarts
from scipy import constants

arts = pyarts.arts
data = Path(__file__).parent

T_SURF = 285.0
T_CMB = 2.725  # Constant::cosmic_microwave_background_temperature
FREQS = [19.35e9, 85.5e9]

neth = arts.TessemNN.from_ascii(str(data / "tessem_sav_net_H.txt"))
netv = arts.TessemNN.from_ascii(str(data / "tessem_sav_net_V.txt"))
atlas = arts.TelsemAtlas.from_ascii(str(data / "telsem_atlas.txt"), month=1)
LAND = atlas.coordinates(330034)
OCEAN = (10.0, 20.0)
assert not atlas.contains(atlas.cell_number(*OCEAN))

ocean = arts.TessemSurfaceScatterer(neth, netv)
land = arts.TelsemSurfaceScatterer(atlas)


def emissivities(name, angle):
    """The emissivity [frequency, (vertical, horizontal)] of the networks or the atlas at an incidence angle [deg]"""
    if name == "ocean":
        return np.array([[net([f, angle, 7.0, T_SURF, 0.035])[0] for net in (netv, neth)] for f in FREQS])
    return np.array([atlas.emissivity(*LAND, angle, f) for f in FREQS])


# %% 1. The emissivity, at the incidence angle of a flat surface

angle = 53.0
point = arts.SurfacePoint()
point.normal = [180.0, 0.0]
point.temperature = T_SURF
point["wind speed"] = 7.0
point["salinity"] = 0.035

for name, model, position in (("ocean", ocean, OCEAN), ("land", land, LAND)):
    props = model.get_surface_scattering_model_properties(
        point, arts.SurfaceSpectralField(), *position, FREQS, [180.0 - angle], [220.0], [angle], [40.0])
    emissivity = np.array(props.emissivity_vector_specular)[:, 0, 0]

    # What the surface emits into each polarization, from unpolarized blackbody radiation
    vertical = emissivity[:, 0, 0] + emissivity[:, 1, 0]
    horizontal = emissivity[:, 0, 0] - emissivity[:, 1, 0]
    np.testing.assert_allclose(np.transpose([vertical, horizontal]), emissivities(name, angle), rtol=1e-12, err_msg=name)

# %% 2. Land and ocean, where the atlas has no ocean, without an atmosphere


def planck(temperature):
    f = np.array(FREQS)[:, None]
    return 2 * constants.h * f**3 / constants.c**2 / np.expm1(constants.h * f / (constants.k * temperature))


ws = pyarts.Workspace()
ws.freq_grid = FREQS
ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.atm_fieldInit(toa=100e3)
ws.jac_targets = arts.JacobianTargets()

ws.surf_fieldEarth()
ws.surf_field["t"] = T_SURF
ws.surf_field["wind speed"] = 7.0
ws.surf_field["salinity"] = 0.035
ws.surf_field["ocean"] = lambda lat, lon: 1.0 * (lat > 5.0)
ws.surf_field["land"] = lambda lat, lon: 1.0 * (lat <= 5.0)

ws.surf_models = arts.MapOfSurfaceScatteringModel()
ws.surf_models.add("ocean", ocean)
ws.surf_models.add("land", land)

ws.ray_path_obs_agendaSetGeometric()
ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelSpecularOnly")

for name, position in (("ocean", OCEAN), ("land", LAND)):
    ws.ray_point.pos = [0.0, *position]
    ws.ray_point.los = [30.0, 40.0]
    ws.spectral_rad_surf_agendaExecute()

    emissivity = emissivities(name, 30.0)
    vertical, horizontal = (emissivity * planck(T_SURF) + (1 - emissivity) * planck(T_CMB)).T
    expected = np.stack([vertical + horizontal, vertical - horizontal, 0 * vertical, 0 * vertical], axis=1) / 2
    np.testing.assert_allclose(np.array(ws.spectral_rad), expected, rtol=0, atol=1e-10 * expected.max(), err_msg=name)

# %% 3. A diffuse part, which a chain for mirrors alone would lose

ws.surf_field["reflectivity"] = 0.2
ws.surf_models.add("land", arts.LambertianSurfaceScatterer("reflectivity"))
try:
    ws.spectral_rad_surf_agendaExecute()
except RuntimeError:
    pass
else:
    raise AssertionError("A diffuse surface must not pass for a mirror")
