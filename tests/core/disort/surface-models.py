"""DISORT and VDISORT above the surface models of *surf_models*.

1. The Lambertian model gives the solver settings its reflectivity, also with the sun and
   a reflectivity that depends on frequency, and the Fresnel model the Fresnel equations.
   Each frequency has the reflection of its own sun, also above a sea that is the same at all.
2. The upward radiance above an absorbing atmosphere is that of a ray traced to the
   same *surf_models*, for every model and for a mix of them by surface masks.

The planet is so large that it is flat, and the ray tracing integrates the diffuse
reflection with the streams of the solvers, so that both solve the same problem.
"""

import os
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts
data = Path(__file__).parent.parent / "surf"

FREQS = [23.8e9, 89e9]
NQUAD, NMODES = 8, 4
T_SURF, T_ATM = 290.0, 240.0
TOA = 10e3
atlas = arts.TelsemAtlas.from_ascii(str(data / "telsem_atlas.txt"), month=1)
LAT, LON = atlas.coordinates(330034)

nodes, weights = np.polynomial.legendre.leggauss(NQUAD // 2)
MU, W = (nodes + 1) / 2, weights / 2  # The streams

ws = pyarts.Workspace()
ws.freq_grid = FREQS

# A planet that is flat over the length of the rays
ws.surf_fieldEarth()
ws.surf_field.ellipsoid = [1e12, 1e12]
ws.surf_field["t"] = T_SURF
ws.surf_field["wind speed"] = 7.0
ws.surf_field["salinity"] = 0.035
ws.surf_field["soil index"] = 2.5
ws.surf_field["mirror reflectivity"] = 0.4
ws.surf_spectral_field["grass reflectivity"] = arts.SpectralGeodeticField3(
    data=np.array([[[0.2]], [[0.6]]]), grid_names=["frequency", "latitude", "longitude"],
    grids=[[20e9, 100e9], [0.0], [0.0]])
GRASS = np.interp(FREQS, [20e9, 100e9], [0.2, 0.6])

MODELS = {
    "grass": arts.LambertianSurfaceScatterer("grass reflectivity"),
    "soil": arts.FresnelSurfaceScatterer("soil index"),
    "mirror": arts.FlatScalarSurfaceScatterer("mirror reflectivity"),
    "sea": arts.TessemSurfaceScatterer(
        *(arts.TessemNN.from_ascii(str(data / f"tessem_sav_net_{pol}.txt")) for pol in "HV")),
    "snow": arts.TelsemSurfaceScatterer(atlas),
}
ws.surf_models = arts.MapOfSurfaceScatteringModel()
for name, model in MODELS.items():
    ws.surf_models.add(name, model)
ws.surf_models.weighting_option = arts.MapOfSurfaceScatteringModel.Weighting.Average


def set_masks(**masks):
    for name in MODELS:
        ws.surf_field[name] = masks.get(name, 0.0)


# A uniform atmosphere, which both ways to solve the problem have without error
ws.abs_speciesSet(species=["H2O-PWR98", "O2-PWR98", "N2-SelfContStandardType"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.atm_fieldInit(toa=TOA)
ws.atm_field["t"] = T_ATM
ws.atm_field["p"] = 5e4
ws.atm_field["H2O"] = 0.002  # So dry that the surface dominates
ws.atm_field["O2"] = 0.21
ws.atm_field["N2"] = 0.78
ws.suns = []

ws.quadrature_dimension = NQUAD
ws.legendre_polynomial_dimension = 1
ws.fourier_mode_dimension = 1  # Nothing depends on the azimuth
ws.max_stepsize = 1001.0
ws.lat, ws.lon = LAT, LON
ws.ray_point.pos = [0.0, LAT, LON]

# %% 1. The settings


def settings(solver, sun, freqs=FREQS, sun_zenith=40.0):
    """The solver's settings with the surface of the models, below a sun of the given strengths and zenith angles"""
    settings = getattr(arts, "VDisortSettings" if solver == "vdisort" else "DisortSettings")()
    settings.freq_grid = freqs
    settings.quadrature_dimension = NQUAD
    settings.fourier_mode_dimension = NMODES
    settings.solar_zenith_angle = np.full(len(freqs), sun_zenith)
    source = np.full(len(freqs), sun, dtype=float)
    settings.solar_source = source if solver == "disort" else source[:, None] * [1.0, 0.0, 0.0, 0.0]
    setattr(ws, f"{solver}_settings", settings)
    getattr(ws, f"{solver}_settingsSurfaceScatteringModel")()
    return getattr(ws, f"{solver}_settings")


set_masks(grass=1.0)
for sun in (False, True):
    # Only the mode 0 of the azimuth has a reflection: R_0 is the reflectivity in DISORT
    scalar = settings("disort", sun)
    expected = np.zeros((len(FREQS), NMODES, NQUAD // 2, NQUAD // 2))
    expected[:, 0] = GRASS[:, None, None]
    np.testing.assert_allclose(scalar.surface_brdf, expected, atol=1e-13)

    # VDISORT has 2 / pi times that, from I to I in the cosine system
    vector = settings("vdisort", sun)
    stokes = np.zeros((len(FREQS), 2, *expected.shape[1:], 4, 4))
    stokes[:, arts.vdisort.cosine_mode, ..., 0, 0] = 2 / np.pi * expected
    np.testing.assert_allclose(vector.surface_brdf, stokes, atol=1e-13)

    for solved in (scalar, vector):
        np.testing.assert_allclose(solved.surface_beam_mu, np.cos(np.deg2rad(40.0)) if sun else np.nan)
    if sun:  # From the sun as from any stream
        np.testing.assert_allclose(scalar.surface_beam_brdf, expected[..., 0], atol=1e-13)
        np.testing.assert_allclose(vector.surface_beam_brdf, stokes[..., 0, :, :], atol=1e-13)

set_masks(soil=1.0)
s = np.sqrt(2.5**2 - 1 + MU**2)
vertical = ((2.5**2 * MU - s) / (2.5**2 * MU + s))**2
horizontal = ((MU - s) / (MU + s))**2
specular = np.asarray(settings("vdisort", False).surface_specular)
np.testing.assert_allclose(specular[..., 0, 0] + specular[..., 0, 1], [vertical] * 2, atol=1e-14)
np.testing.assert_allclose(specular[..., 0, 0] - specular[..., 0, 1], [horizontal] * 2, atol=1e-14)
assert np.asarray(settings("vdisort", False).surface_brdf).size == 0

# DISORT reflects the mean of the vertical and the horizontal polarization
scalar = settings("disort", False)
np.testing.assert_allclose(scalar.surface_specular, [(vertical + horizontal) / 2] * 2, atol=1e-14)

# A rough sea, against the sums over the azimuth of its reflection into the streams from these and from each sun
waves = arts.CoxMunkSurfaceScatterer("wind speed", "water index")
ws.surf_field["water index"] = 5.0
ws.surf_models.add("waves", waves)
ws.surf_field["waves"] = 1.0
set_masks()

sun_strength = np.array([1.0, 1.0, 1.0, 0.0, 1.0])
sun_zenith = np.array([30.0, 60.0, 30.0, 30.0, 120.0])
MU_SUN = np.where((sun_strength > 0) & (sun_zenith < 90), np.cos(np.deg2rad(sun_zenith)), np.nan)

azimuth = np.arange(0.0, 360.0, 0.5)
point = ws.surf_field(LAT, LON)
point.normal = [180.0, 0.0]


def modes(mu_in):
    """(2 - delta_m0) times the mean of the reflection times cos(m azimuth) [m, out, in]"""
    brdf = np.asarray(waves.get_surface_scattering_model_properties(
        point, arts.SurfaceSpectralField(), LAT, LON, [FREQS[0]], np.rad2deg(np.arccos(mu_in)), azimuth,
        np.rad2deg(np.arccos(MU)), [180.0]).brdf_matrix_diffuse)[0, :, :, :, 0, 0, 0]
    cosines = np.cos(np.arange(NMODES)[:, None] * np.deg2rad(azimuth)) * np.where(np.arange(NMODES) == 0, 1, 2)[:, None]
    return np.einsum("mk,jki->mij", cosines, brdf) / len(azimuth)


for solver in ("disort", "vdisort"):
    solved = settings(solver, sun_strength, np.linspace(20e9, 100e9, len(sun_strength)), sun_zenith)
    diffuse, beam = np.asarray(solved.surface_brdf), np.asarray(solved.surface_beam_brdf)
    if solver == "vdisort":
        diffuse, beam = (np.pi / 2 * x[:, arts.vdisort.cosine_mode, ..., 0, 0] for x in (diffuse, beam))

    np.testing.assert_allclose(solved.surface_beam_mu, MU_SUN, atol=1e-14)
    for i, mu_sun in enumerate(MU_SUN):
        np.testing.assert_allclose(diffuse[i], modes(MU), atol=1e-8, err_msg=f"{solver}, frequency {i}")
        if not np.isnan(mu_sun):
            np.testing.assert_allclose(beam[i], modes(mu_sun[None])[..., 0], atol=1e-8, err_msg=f"{solver}, sun {i}")

ws.surf_field["waves"] = 0.0
set_masks(soil=1.0)

with tempfile.TemporaryDirectory() as path:
    scalar.savexml(f"{path}/settings.xml")
    np.testing.assert_array_equal(arts.DisortSettings.fromxml(f"{path}/settings.xml").surface_specular,
                                  scalar.surface_specular)

# %% 2. The upward radiance at 9 km

ws.disort_settings_agendaSetup(surf_setting="ThermalSurfaceScatteringModel")
ws.vdisort_settings_agendaSetup(surf_setting="ThermalSurfaceScatteringModel")

ws.ray_path_obs_agendaSetGeometric()
ws.spectral_rad_obs_agendaSet(option="PathAndRadiance")
ws.spectral_rad_path_agendaSet(option="Emission")
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_incoming_agendaSet(option="Emission")
ws.spectral_rad_closed_surf_agendaSet(option="Blackbody")
ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelNoDirect")

# The integral over the hemisphere of an axisymmetric radiance, with weights that hold the cosine and sum to 1
za = np.rad2deg(np.arccos(MU))
ws.zen_grid = za[::-1]
ws.zen_grid_weights = (2 * MU * W)[::-1]
ws.az_grid = [0.0]
ws.az_grid_weights = [1.0]

MASKS = {name: {name: 1.0} for name in MODELS}
MASKS["mix"] = {"grass": 1.0, "soil": 2.0, "mirror": 0.5, "sea": 1.5}

fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained", sharex=True)
for (name, masks), ax in zip(MASKS.items(), axes.flat):
    set_masks(**masks)
    ws.disort_spectral_rad_fieldProfile()
    ws.vdisort_spectral_rad_fieldProfile()

    field = ws.vdisort_spectral_rad_field
    alt = np.asarray(field.alt_grid)[1]
    solved_za = np.asarray(field.zen_grid)
    up = solved_za < 90.0
    vector = np.asarray(field.data)[:, 0, 0, up]
    scalar = np.asarray(ws.disort_spectral_rad_field.data)[:, 0, 0, np.asarray(ws.disort_spectral_rad_field.zen_grid) < 90]

    traced = []
    for angle in solved_za[up]:
        ws.ray_pathGeometric(pos=[alt, LAT, LON], los=[180.0 - angle, 0.0])
        ws.spectral_radClearskyEmission()
        traced.append(np.array(ws.spectral_rad))
    traced = np.array(traced).swapaxes(0, 1)

    for i, (freq, color) in enumerate(zip(FREQS, ("C0", "C1"))):
        scale = traced[i, :, 0].max()
        ax.plot(solved_za[up], traced[i, :, 0] / scale, color=color, label=f"I, {freq / 1e9} GHz, ray tracing")
        ax.plot(solved_za[up], scalar[i] / scale, "x", color=color, label="I, DISORT")
        ax.plot(solved_za[up], vector[i, :, 0] / scale, "+", color=color, label="I, VDISORT")
        ax.plot(solved_za[up], 1 + traced[i, :, 1] / scale, "--", color=color, label="1 + Q, ray tracing")
        ax.plot(solved_za[up], 1 + vector[i, :, 1] / scale, "o", mfc="none", color=color, label="1 + Q, VDISORT")
    ax.set_title(name)
    ax.set_xlabel("Zenith angle [deg]")
    ax.set_ylabel("Relative radiance")

    print(f"{name:7s} DISORT {np.abs(scalar / traced[..., 0] - 1).max():.1e}, "
          f"VDISORT {np.abs((vector - traced) / traced[..., :1]).max():.1e}, "
          f"largest Q/I {np.abs(traced[..., 1] / traced[..., 0]).max():.2f}")
    np.testing.assert_allclose(scalar, traced[..., 0], rtol=1e-6, err_msg=f"DISORT: {name}")
    np.testing.assert_allclose(vector / traced[..., :1], traced / traced[..., :1], atol=1e-6, err_msg=f"VDISORT: {name}")

axes.flat[0].legend(fontsize="x-small")
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
plt.close(fig)
