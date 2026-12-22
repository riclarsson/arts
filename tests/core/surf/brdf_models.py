"""The diffuse surface models of Hapke, Rahman-Pinty-Verstraete, Ross-Li and Cox-Munk.

1. Their reflection has the values of DISORT 4, from its test problem 14.
2. DISORT and VDISORT get the azimuthal Fourier modes of the reflection, with the
   parameters of each frequency, between the streams and from the sun.

The derivatives by the parameters are tested in surface_scattering_model_jacobian.py.
"""

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts

# The scatterers, and their parameters [SI, but the angle of the hot spot in degrees] at two frequencies, the first
# of which has those of the test problem
MODELS = {
    "hapke": (arts.HapkeSurfaceScatterer("amplitude", "width", "albedo"),
              {"amplitude": [1.0, 0.8], "width": [0.06, 0.1], "albedo": [0.6, 0.7]}),
    "rpv": (arts.RPVSurfaceScatterer("rho0", "kappa", "asymmetry", "hotspot"),
            {"rho0": [0.027, 0.04], "kappa": [0.647, 0.7], "asymmetry": [-0.169, -0.1], "hotspot": [0.1, 0.2]}),
    "ross-li": (arts.RossLiSurfaceScatterer("isotropic", "volumetric", "geometric", "hotspot angle"),
                {"isotropic": [0.091, 0.1], "volumetric": [0.02, 0.03], "geometric": [0.01, 0.005],
                 "hotspot angle": [1.5, 3.0]}),
    "cox-munk": (arts.CoxMunkSurfaceScatterer("wind speed", "n", shadowing=False),
                 {"wind speed": [12.0, 7.0], "n": [1.34, 1.4]}),
}


def reflection(name, i, mu_out, mu_in, azimuth):
    """The reflection of the intensity per steradian by a model, with the parameters of frequency i"""
    model, parameters = MODELS[name]
    values = [x[i] for x in parameters.values()]
    if name == "cox-munk":
        return np.asarray(model.brdf(mu_out, mu_in, azimuth, *values, model.shadowing))[0, 0]
    return model.brdf(mu_out, mu_in, azimuth, *values)


# %% 1. The radiance [azimuth, direction] that a beam of 30 degrees and irradiance 1 across it gives

MU0 = np.cos(np.deg2rad(30.0))
MU = [0.1, 0.2, 0.5, 1.0]
DISORT4 = {
    "hapke": ([0.0, 90.0, 180.0], [[0.0519252, 0.0517173, 0.0500654, 0.0536730],
                                   [0.0640461, 0.0626774, 0.0581123, 0.0536730],
                                   [0.0777477, 0.0754426, 0.0693954, 0.0536730]]),
    "rpv": ([0.0, 90.0, 180.0], [[0.0466076, 0.0388121, 0.0333376, 0.0477098],
                                 [0.0590715, 0.0497124, 0.0435047, 0.0477099],
                                 [0.0782148, 0.0668223, 0.0614060, 0.0477098]]),
    "ross-li": ([0.0, 90.0, 180.0], [[0.0142562, 0.0441596, 0.0611839, 0.0727943],
                                     [0.0385329, 0.0561919, 0.0660729, 0.0727943],
                                     [0.0648269, 0.0700422, 0.0744868, 0.0727943]]),
    "cox-munk": ([0.0, 45.0, 90.0], [[0.0169062, 0.0164195, 0.0268003, 0.00985518],
                                     [0.000160887, 0.000387836, 0.00374155, 0.00985518],
                                     [2.40499e-9, 4.45562e-8, 3.22034e-5, 0.00985518]]),
}

for name, (azimuths, expected) in DISORT4.items():
    radiance = [[MU0 * reflection(name, 0, mu, MU0, np.deg2rad(azimuth)) for mu in MU] for azimuth in azimuths]
    np.testing.assert_allclose(radiance, expected, rtol=2e-5, atol=1e-9, err_msg=name)

# %% 2. The Fourier modes in the settings of the solvers

FREQS = [4e14, 6e14]
NQUAD, NMODES = 8, 4
nodes = np.polynomial.legendre.leggauss(NQUAD // 2)[0]
STREAMS = (nodes + 1) / 2

ws = pyarts.Workspace()
ws.surf_fieldEarth()
ws.ray_point.pos = [0.0, 0.0, 0.0]


def modes(name, i, mu_in):
    """(2 - delta_m0) times the integral of the reflection times cos(m azimuth) over half a circle [mode, stream]"""
    azimuth = np.deg2rad(np.arange(0.0, 360.0, 0.5))
    values = np.array([[reflection(name, i, mu, mu_in, x) for x in azimuth] for mu in STREAMS])
    return np.array([(1 if m == 0 else 2) * np.pi * (values * np.cos(m * azimuth)).mean(axis=1) for m in range(NMODES)])


for name, (model, parameters) in MODELS.items():
    ws.surf_models = arts.MapOfSurfaceScatteringModel()
    ws.surf_models.add(name, model)
    ws.surf_spectral_field = arts.SurfaceSpectralField()
    for key, values in parameters.items():
        ws.surf_spectral_field[key] = arts.SpectralGeodeticField3(
            data=np.reshape(values, (2, 1, 1)), grid_names=["frequency", "latitude", "longitude"],
            grids=[FREQS, [0.0], [0.0]])

    for solver, settings in (("disort", arts.DisortSettings()), ("vdisort", arts.VDisortSettings())):
        settings.freq_grid = FREQS
        settings.quadrature_dimension = NQUAD
        settings.fourier_mode_dimension = NMODES
        settings.solar_zenith_angle = [30.0, 30.0]
        settings.solar_source = [1.0, 1.0] if solver == "disort" else np.array([[1.0, 0.0, 0.0, 0.0]] * 2)
        setattr(ws, f"{solver}_settings", settings)
        getattr(ws, f"{solver}_settingsSurfaceScatteringModel")(azimuth_quadrature_points=400)
        settings = getattr(ws, f"{solver}_settings")

        streams, beam = np.asarray(settings.surface_brdf), np.asarray(settings.surface_beam_brdf)
        if solver == "vdisort":  # From I to I in the cosine system, 2 / pi times the modes of DISORT
            streams, beam = (np.pi / 2 * x[:, arts.vdisort.cosine_mode, ..., 0, 0] for x in (streams, beam))

        # A hot spot has a cusp in the azimuth, which limits the accuracy of the integrals over it
        for i in range(2):
            for values, mu_in in ((streams[i, ..., 1], STREAMS[1]), (beam[i], MU0)):
                expected = modes(name, i, mu_in)
                np.testing.assert_allclose(values, expected, rtol=0, atol=5e-4 * expected.max(),
                                           err_msg=f"{solver}: {name} at {FREQS[i]} Hz")
