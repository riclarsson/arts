"""The derivatives of the surface scattering models by what is stored in the surface fields.

The models read their parameters from surf_field and surf_spectral_field, so
that these are Jacobian targets as any other property of the fields.

1. The Jacobian of the four methods of the models is that of perturbing the
   stored values: of the parameters of the models, of the surface temperature,
   and of the masks that weight the models.
2. The derivative of the Fresnel reflectance holds beyond total reflection.
3. The reflectivity spectrum of a surface is retrieved.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts
data = os.path.dirname(os.path.abspath(__file__))

FREQS = np.array([25e9, 170e9])
LAT = [-1.0, 2.0]
LON = [-2.0, 1.0]


def grey(values):
    """Data of surf_field"""
    return arts.GeodeticField2(
        data=np.reshape(values, (2, 2)), grid_names=["latitude", "longitude"], grids=[LAT, LON])


def spectral(values):
    """Data of surf_spectral_field, on another frequency grid than that of the radiation"""
    return arts.SpectralGeodeticField3(
        data=np.reshape(values, (2, 2, 2)), grid_names=["frequency", "latitude", "longitude"],
        grids=[[20e9, 200e9], LAT, LON])


def direction(za, aa):
    """East, north and up of a zenith and azimuth angle [deg]"""
    za, aa = np.deg2rad(za), np.deg2rad(aa)
    return np.array([np.sin(za) * np.sin(aa), np.sin(za) * np.cos(aa), np.cos(za)])


# %% 1. All models on sloping ground, with the sun in the glint

# The target, its stored values, and its perturbation
GREY = {
    "t": ([285.0, 290.0, 295.0, 280.0], 1e-3),
    "wind speed": ([7.0, 8.0, 6.0, 9.0], 1e-4),
    "salinity": ([0.030, 0.035, 0.033, 0.031], 1e-6),
    "mirror reflectivity": ([0.3, 0.4, 0.5, 0.2], 1e-6),
    "grass": ([1.0, 0.8, 0.6, 1.2], 1e-6),
    "ice": ([0.5, 0.6, 0.7, 0.4], 1e-6),
    "mirror": ([0.3, 0.2, 0.4, 0.5], 1e-6),
    "sea": ([1.5, 1.3, 1.4, 1.6], 1e-6),
    "rock": ([0.0, 0.0, 0.0, 0.0], 1e-6),
    "soil": ([0.4, 0.5, 0.6, 0.3], 1e-6),
    "canopy": ([0.6, 0.4, 0.5, 0.7], 1e-6),
    "crops": ([0.5, 0.7, 0.4, 0.6], 1e-6),
    "waves": ([0.7, 0.6, 0.8, 0.5], 1e-6),
    "soil amplitude": ([1.0, 0.8, 0.9, 1.1], 1e-6),
    "soil width": ([0.06, 0.08, 0.10, 0.07], 1e-6),
    "soil albedo": ([0.6, 0.5, 0.7, 0.4], 1e-6),
    "canopy rho0": ([0.027, 0.03, 0.04, 0.02], 1e-6),
    "canopy kappa": ([0.647, 0.7, 0.6, 0.8], 1e-6),
    "canopy asymmetry": ([-0.169, -0.1, -0.2, 0.1], 1e-6),
    "canopy hotspot": ([0.1, 0.2, 0.15, 0.3], 1e-6),
    "crops isotropic": ([0.091, 0.1, 0.08, 0.12], 1e-6),
    "crops volumetric": ([0.02, 0.03, 0.04, 0.01], 1e-6),
    "crops geometric": ([0.01, 0.02, 0.005, 0.015], 1e-6),
    "crops hotspot angle": ([1.5, 2.0, 3.0, 2.5], 1e-4),
}
SPECTRAL = {
    "grass reflectivity": ([0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45], 1e-6),
    "ice refractive index": ([1.70, 1.75, 1.80, 1.85, 1.60, 1.65, 1.55, 1.50], 1e-6),
    "waves refractive index": ([5.0, 5.5, 6.0, 6.5, 4.0, 4.5, 3.5, 3.0], 1e-6),
    "waves absorption": ([2.5, 2.4, 2.3, 2.2, 2.0, 1.8, 1.6, 1.4], 1e-6),
}

ws = pyarts.Workspace()
ws.freq_grid = FREQS
ws.abs_species = ["H2O-PWR98", "O2-PWR98"]
ws.abs_bands = {}
ws.abs_predef_dataInit()
ws.spectral_propmat_agendaAuto()
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.measurement_sensorsInit()

ws.surf_fieldEarth()
ws.surf_field["h"] = arts.GeodeticField2(  # A hillside
    data=[[1000.0, 3500.0], [2000.0, 4500.0]], grid_names=["latitude", "longitude"], grids=[[-0.05, 0.05]] * 2)
ws.surf_field["h"].set_extrapolation("Nearest")
for key, (values, _) in GREY.items():
    ws.surf_field[key] = grey(values)
for key, (values, _) in SPECTRAL.items():
    ws.surf_spectral_field[key] = spectral(values)
ws.surf_field["rock reflectivity"] = 0.6

models = arts.MapOfSurfaceScatteringModel()
models.add("grass", arts.LambertianSurfaceScatterer("grass reflectivity"))
models.add("rock", arts.LambertianSurfaceScatterer("rock reflectivity"))
models.add("ice", arts.FresnelSurfaceScatterer("ice refractive index"))
models.add("mirror", arts.FlatScalarSurfaceScatterer("mirror reflectivity"))
models.add("soil", arts.HapkeSurfaceScatterer("soil amplitude", "soil width", "soil albedo"))
models.add("canopy", arts.RPVSurfaceScatterer("canopy rho0", "canopy kappa", "canopy asymmetry", "canopy hotspot"))
models.add("crops", arts.RossLiSurfaceScatterer(
    "crops isotropic", "crops volumetric", "crops geometric", "crops hotspot angle"))
models.add("waves", arts.CoxMunkSurfaceScatterer("wind speed", "waves refractive index", "waves absorption"))
models.add("sea", arts.TessemSurfaceScatterer(
    *(arts.TessemNN.from_ascii(os.path.join(data, f"tessem_sav_net_{pol}.txt")) for pol in "HV")))

ws.max_stepsize = 20e3
ws.ray_path_obs_agendaSetGeometric()
ws.spectral_rad_obs_agendaSet(option="PathAndRadiance")
ws.spectral_rad_path_agendaSet(option="Emission")
ws.spectral_rad_space_agendaSet(option="SunOrCosmicBackground")
ws.spectral_rad_incoming_agendaSet(option="Emission")
ws.spectral_rad_closed_surf_agendaSet(option="Blackbody")
ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModel")

los = [35.0, 20.0]
point = ws.surf_field(0.0, 0.0)
ws.ray_point.pos = [point.elevation, 0.0, 0.0]
ws.ray_point.los = los

normal = direction(*point.normal)
east, north, up = 2 * (normal @ direction(*los)) * normal - direction(*los)
ws.sunBlackbody(lat=np.rad2deg(np.arcsin(north)), lon=np.rad2deg(np.arctan2(east, up)))
ws.suns = [ws.sun]

ws.zen_grid = [20.0, 50.0]
ws.az_grid = [100.0, 280.0]
ws.zen_grid_weights = [0.2, 0.3]
ws.az_grid_weights = [0.5, 0.5]


def radiance(targets):
    ws.jac_targetsInit()
    for key in targets:
        if key in GREY:
            ws.jac_targetsAddSurface(target=arts.SurfaceKey.t if key == "t" else key, d=GREY[key][1])
        else:
            ws.jac_targetsAddSurfaceSpectral(target=key)
    ws.jac_targetsFinalize()
    ws.spectral_rad_surf_agendaExecute()
    return np.array(ws.spectral_rad), np.array(ws.spectral_rad_jac)


def perturbed(key):
    """The derivatives of the radiance by the stored values of a property, from perturbing them"""
    field, make = (ws.surf_field, grey) if key in GREY else (ws.surf_spectral_field, spectral)
    values, d = (GREY if key in GREY else SPECTRAL)[key]

    out = []
    for i in range(len(values)):
        rads = []
        for step in (d, 0.0 if key == "rock" else -d):  # Masks cannot be negative
            x = np.array(values)
            x[i] += step
            field[key] = make(x)
            rads.append(radiance([])[0])
        out.append((rads[0] - rads[1]) / (d if key == "rock" else 2 * d))
    field[key] = make(values)
    return np.stack(out, axis=1)


for weighting in ("Average", "Maximum"):
    models.weighting_option = getattr(arts.MapOfSurfaceScatteringModel.Weighting, weighting)
    ws.surf_models = models

    keys = [*GREY, *SPECTRAL]
    rad, jac = radiance(keys)
    assert np.all(rad[:, 0] > 0.0)

    fig, axes = plt.subplots(4, 7, figsize=(22, 12), layout="constrained")
    start = 0
    for key, ax in zip(keys, axes.flat):
        reference = perturbed(key)
        columns = jac[:, start:start + reference.shape[1]]
        start += reference.shape[1]

        for stokes, color in zip("IQU", ("C0", "C1", "C2")):
            ax.plot(columns[..., "IQU".index(stokes)].ravel(), "-", color=color, label=f"{stokes}, analytical")
            ax.plot(reference[..., "IQU".index(stokes)].ravel(), "x", color=color, label=f"{stokes}, perturbed")
        ax.set_title(key)
        ax.set_xlabel("Stored value and frequency")

        # TESSEM itself is differentiated by a perturbation
        scale = np.abs(rad[:, 0]).max() if weighting == "Maximum" else np.abs(reference).max()
        assert weighting == "Maximum" or scale > 0.0, f"The radiance depends on {key}"
        np.testing.assert_allclose(columns, reference, rtol=0.0, atol=2e-5 * scale, err_msg=f"{weighting}: {key}")
    assert start == jac.shape[1]

    axes.flat[0].legend(fontsize="small")
    for ax in axes.flat[len(keys):]:
        ax.axis("off")
    fig.suptitle(f"Derivatives of the surface radiance by stored values, {weighting} weighting")
    if "ARTS_HEADLESS" not in os.environ:
        plt.show()
    plt.close(fig)

# %% 2. The Fresnel reflectance of a surface seen from a denser medium, with a critical angle of 48.6 degrees

ws.surf_field["h"] = 0.0
ws.surf_field["glass"] = 1.0
ws.surf_models = arts.MapOfSurfaceScatteringModel()
ws.surf_models.add("glass", arts.FresnelSurfaceScatterer("scalar refractive index"))
ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelSpecularOnly")
ws.ray_point.pos = [0.0, 0.0, 0.0]
ws.ray_point.nreal = 2.0

for za in (0.0, 30.0, 48.0, 49.0, 70.0):
    ws.ray_point.los = [za, 0.0]

    def reflected(index):
        ws.surf_field["scalar refractive index"] = index
        ws.jac_targetsInit()
        ws.jac_targetsAddSurface(target="scalar refractive index")
        ws.jac_targetsFinalize()
        ws.spectral_rad_surf_agendaExecute()
        return np.array(ws.spectral_rad), np.array(ws.spectral_rad_jac)[:, 0]

    rad, jac = reflected(1.5)
    reference = (reflected(1.5 + 1e-6)[0] - reflected(1.5 - 1e-6)[0]) / 2e-6
    np.testing.assert_allclose(jac, reference, rtol=0, atol=1e-6 * rad.max(), err_msg=f"{za} deg")

    # Beyond the critical angle nothing is emitted, whatever the index
    assert (np.abs(jac).max() > 0.01 * rad.max()) == (za < 48.6), f"The index of the medium above matters at {za} deg"

# %% 3. The retrieval of a reflectivity spectrum

truth = np.array([0.1, 0.3, 0.25, 0.5])
bands = [20e9, 80e9, 140e9, 200e9]


def spectrum(values):
    return arts.SpectralGeodeticField3(
        data=np.reshape(values, (-1, 1, 1)), grid_names=["frequency", "latitude", "longitude"],
        grids=[bands, [0.0], [0.0]])


ws.suns = []  # The spectrum of the sun of part 1 is on another frequency grid
ws.freq_grid = np.linspace(21e9, 199e9, 10)
ws.surf_field["t"] = 285.0
ws.surf_field["grass"] = 1.0
ws.surf_models = arts.MapOfSurfaceScatteringModel()
ws.surf_models.add("grass", arts.LambertianSurfaceScatterer("grass reflectivity"))
ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelNoDirect")
ws.spectral_rad_transform_op = "Tb"
ws.measurement_sensorsSimple(pos=[300e3, 0.0, 0.0], los=[180.0, 0.0])

ws.surf_spectral_field["grass reflectivity"] = spectrum(truth)
ws.oemInit()
ws.oemAddSurfaceSpectral(target="grass reflectivity", matrix=np.eye(len(truth)) * 10.0)
ws.jac_targetsFinalize()
ws.measurement_vecFromSensor()

ws.surf_spectral_field["grass reflectivity"] = spectrum(np.full(len(truth), 0.2))
ws.model_state_vecFromData()
ws.oemSetApriori()
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=1e-6)
ws.oemFinalizeDiagonal()
ws.oemCalc(settings="gn")

retrieved = np.array(ws.oem.model_state_vec)
print("Reflectivity spectrum:", truth, "retrieved:", retrieved)
np.testing.assert_allclose(retrieved, truth, atol=1e-5)
