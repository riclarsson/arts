#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <python_interface.h>
#include <surf_spectral_field.h>
#include <surface_scattering/lambertian.h>
#include <surface_scattering/surface_scattering_model.h>
#include <surface_scattering/surface_scattering_properties.h>

#include "hpy_arts.h"

namespace Python {

namespace {
template <typename T> void model_interface(py::class_<T>& c, const char* doc) {
  c.def(
      "get_surface_scattering_model_properties",
      [](const T&                    self,
         const SurfacePoint&         surf_point,
         const SurfaceSpectralField& surf_spectral_field,
         Numeric                     lat,
         Numeric                     lon,
         const AscendingGrid&        f_grid,
         const Vector&               za_inc_grid,
         const Vector&               aa_inc_grid,
         const Vector&               za_scat_grid,
         const Vector&               aa_scat_grid,
         Numeric                     n_above) {
        return self.get_surface_scattering_model_properties(surf_point,
                                                            surf_spectral_field,
                                                            lat,
                                                            lon,
                                                            n_above,
                                                            f_grid,
                                                            za_inc_grid,
                                                            aa_inc_grid,
                                                            za_scat_grid,
                                                            aa_scat_grid);
      },
      "surf_point"_a,
      "surf_spectral_field"_a,
      "lat"_a,
      "lon"_a,
      "f_grid"_a,
      "za_inc_grid"_a,
      "aa_inc_grid"_a,
      "za_scat_grid"_a,
      "aa_scat_grid"_a,
      "n_above"_a = 1.0,
      doc);
}
}  // namespace

void py_surface_scattering(py::module_& m) try {
  //
  // SurfaceScatteringModelProperties
  //
  py::class_<surface_scattering::SurfaceScatteringModelProperties>(m, "SurfaceScatteringModelProperties")
      .def(py::init<>())
      .def_rw(
          "brdf_matrix_diffuse",
          &surface_scattering::SurfaceScatteringModelProperties::brdf_matrix_diffuse,
          "Diffuse BRDF Mueller matrix: dims [nf, nza_inc, naa_inc, nza_scat, naa_scat, 4, 4]\n\nNone if no model provides a diffuse component.\n\n.. :class:`~pyarts3.arts.MuelmatTensor5 | None`")
      .def_rw(
          "emissivity_vector_diffuse",
          &surface_scattering::SurfaceScatteringModelProperties::emissivity_vector_diffuse,
          "Diffuse emissivity vector: dims [nf, nza_scat, naa_scat, 4, 4]\n\nNone if no model provides a diffuse component.\n\n.. :class:`~pyarts3.arts.MuelmatTensor3 | None`")
      .def_rw(
          "brdf_matrix_specular",
          &surface_scattering::SurfaceScatteringModelProperties::brdf_matrix_specular,
          "Specular BRDF Mueller matrix: dims [nf, nza_inc, naa_inc, nza_scat, naa_scat, 4, 4]\n\nNone if no model provides a specular component.\n\n.. :class:`~pyarts3.arts.MuelmatTensor5 | None`")
      .def_rw(
          "emissivity_vector_specular",
          &surface_scattering::SurfaceScatteringModelProperties::emissivity_vector_specular,
          "Specular emissivity vector: dims [nf, nza_scat, naa_scat, 4, 4]\n\nNone if no model provides a specular component.\n\n.. :class:`~pyarts3.arts.MuelmatTensor3 | None`")
      .doc() =
      "Bulk surface scattering properties (BRDF matrix + emissivity vector).\n\nComponents that no contributing model physically provides are None.";

  //
  // LambertianSurfaceScatterer
  //
  py::class_<LambertianSurfaceScatterer> lss(m, "LambertianSurfaceScatterer");
  lss.def(py::init<String>(),
          "reflectivity"_a,
          R"(Create a Lambertian surface scatterer.

Parameters
----------
reflectivity : str
    Name of the reflectivity, a property of the spectral surface field or of
    the surface field.  Values must be in [0, 1].
)")
      .def_rw("reflectivity",
              &LambertianSurfaceScatterer::reflectivity,
              "Name of the reflectivity in the spectral surface field or the surface field\n\n.. :class:`str`");
  model_interface(lss, "Compute bulk surface scattering properties for this Lambertian model");
  generic_interface(lss);
  lss.doc() = R"(Lambertian (isotropic) surface scattering model.

The reflectivity is a property of the :class:`~pyarts3.arts.SurfaceSpectralField`
or, if it does not depend on frequency, of the :class:`~pyarts3.arts.SurfaceField`.
The model holds its name.
)";

  //
  // FresnelSurfaceScatterer
  //
  py::class_<FresnelSurfaceScatterer> fss(m, "FresnelSurfaceScatterer");
  fss.def(py::init<String, std::optional<Numeric>, String>(),
          "refractive_index"_a,
          "n1"_a                    = py::none(),
          "refractive_index_imag"_a = "",
          R"(Create a Fresnel surface scatterer.

Parameters
----------
refractive_index : str
    Name of the (real part of the) refractive index of the surface (medium 2),
    a property of the spectral surface field or of the surface field.  Values
    must be positive.
n1 : float or None
    Refractive index of the medium the radiation propagates in (must be > 0).
    None, it is that of the ray at the surface.
refractive_index_imag : str
    Name of the imaginary part of the refractive index of the surface, which
    is positive if it absorbs.  Empty, there is none.
)")
      .def_rw(
          "refractive_index",
          &FresnelSurfaceScatterer::refractive_index,
          "Name of the refractive index of the surface (medium 2) in the spectral surface field or the surface field\n\n.. :class:`str`")
      .def_rw(
          "n1",
          &FresnelSurfaceScatterer::n1,
          "Refractive index of the medium the radiation propagates in, or None for that of the ray at the surface\n\n.. :class:`~pyarts3.arts.Numeric | None`")
      .def_rw("refractive_index_imag",
              &FresnelSurfaceScatterer::refractive_index_imag,
              "Name of the imaginary part of the refractive index of the surface, or empty\n\n.. :class:`str`");
  model_interface(fss, "Compute bulk surface scattering properties for this Fresnel model");
  generic_interface(fss);
  fss.doc() = R"(Fresnel (specular) surface scattering model.

The refractive index of the surface (medium 2) is a property of the
:class:`~pyarts3.arts.SurfaceSpectralField` or, if it does not depend on
frequency, of the :class:`~pyarts3.arts.SurfaceField`.  The model holds its
name, or the names of its real and imaginary parts.  The refractive index of
the incident medium is that of the ray at the surface, unless the model has
one in ``n1``.
The model fills the specular BRDF and the complementary emissivity, both at
the incidence angle to the normal of the surface point; the diffuse tensors
are None.
)";

  //
  // FlatScalarSurfaceScatterer
  //
  py::class_<FlatScalarSurfaceScatterer> fsc(m, "FlatScalarSurfaceScatterer");
  fsc.def(py::init<String>(),
          "reflectivity"_a,
          R"(Create a flat-scalar surface scatterer.

Parameters
----------
reflectivity : str
    Name of the scalar reflectivity, a property of the spectral surface field
    or of the surface field.  Values must be in [0, 1].
)")
      .def_rw("reflectivity",
              &FlatScalarSurfaceScatterer::reflectivity,
              "Name of the scalar reflectivity in the spectral surface field or the surface field\n\n.. :class:`str`");
  model_interface(fsc, "Compute bulk surface scattering properties for this flat-scalar model");
  generic_interface(fsc);
  fsc.doc() = R"(Flat-scalar (specular) surface scattering model.

The scalar reflectivity is a property of the
:class:`~pyarts3.arts.SurfaceSpectralField` or, if it does not depend on
frequency, of the :class:`~pyarts3.arts.SurfaceField`.  The model holds its
name.  The model fills the specular BRDF, which is ``diag(R, R, -R, -R)`` in
the plane of incidence, and the complementary emissivity; the diffuse tensors
are None.

A power reflectance has no phase between the two polarizations, so this is an
isotropic mirror, which reverses circular polarization.
)";

  //
  // TessemSurfaceScatterer
  //
  py::class_<TessemSurfaceScatterer> tss(m, "TessemSurfaceScatterer");
  tss.def(py::init<>())
      .def(
          "__init__",
          [](TessemSurfaceScatterer* self, TessemNN neth, TessemNN netv) {
            new (self) TessemSurfaceScatterer{.neth = std::move(neth), .netv = std::move(netv)};
          },
          "neth"_a,
          "netv"_a,
          R"(Create a TESSEM surface scatterer.

Parameters
----------
neth : TessemNN
    Neural network of the horizontal emissivity.
netv : TessemNN
    Neural network of the vertical emissivity.
)")
      .def_rw("neth",
              &TessemSurfaceScatterer::neth,
              "Neural network of the horizontal emissivity\n\n.. :class:`~pyarts3.arts.TessemNN`")
      .def_rw("netv",
              &TessemSurfaceScatterer::netv,
              "Neural network of the vertical emissivity\n\n.. :class:`~pyarts3.arts.TessemNN`");
  model_interface(tss, "Compute bulk surface scattering properties for this TESSEM model");
  tss.doc() = R"(TESSEM (specular) ocean surface scattering model.

The emissivity is that of TESSEM2 from the temperature and the properties
``"wind speed"`` [m/s] and ``"salinity"`` [kg/kg] of the surface point.  The
model fills the specular BRDF and the complementary emissivity; the diffuse
tensors are None.

The model gives the power reflectances of the two polarizations but not the
phase between them, so the U and V diagonal elements in the plane of incidence
are minus the geometric mean of the two, as for a loss-free Fresnel surface
below the Brewster angle.
)";
  generic_interface(tss);

  //
  // TelsemSurfaceScatterer
  //
  py::class_<TelsemSurfaceScatterer> tls(m, "TelsemSurfaceScatterer");
  tls.def(py::init<>())
      .def(
          "__init__",
          [](TelsemSurfaceScatterer* self, TelsemAtlas atlas, Numeric max_distance) {
            new (self) TelsemSurfaceScatterer{.atlas = std::move(atlas), .max_distance = max_distance};
          },
          "atlas"_a,
          "max_distance"_a = -1.0,
          R"(Create a TELSEM surface scatterer.

Parameters
----------
atlas : TelsemAtlas
    The monthly atlas.
max_distance : float
    Largest distance [deg] to the nearest atlas cell, or negative to demand
    that the atlas has the cell of the position itself.
)")
      .def_rw("atlas", &TelsemSurfaceScatterer::atlas, "The monthly atlas\n\n.. :class:`~pyarts3.arts.TelsemAtlas`")
      .def_rw("max_distance",
              &TelsemSurfaceScatterer::max_distance,
              "Largest distance to the nearest atlas cell [deg], or negative\n\n.. :class:`~pyarts3.arts.Numeric`");
  model_interface(tls, "Compute bulk surface scattering properties for this TELSEM model");
  tls.doc() = R"(TELSEM (specular) land surface scattering model.

The emissivity is that of the TELSEM2 atlas at the position of the surface
point, interpolated in frequency and incidence angle.  The model fills the
specular BRDF and the complementary emissivity; the diffuse tensors are None.

The model gives the power reflectances of the two polarizations but not the
phase between them, so the U and V diagonal elements in the plane of incidence
are minus the geometric mean of the two, as for a loss-free Fresnel surface
below the Brewster angle.
)";
  generic_interface(tls);

  //
  // HapkeSurfaceScatterer
  //
  py::class_<HapkeSurfaceScatterer> hss(m, "HapkeSurfaceScatterer");
  hss.def(py::init<>())
      .def(
          "__init__",
          [](HapkeSurfaceScatterer* self,
             String                 opposition_amplitude,
             String                 opposition_width,
             String                 single_scat_albedo) {
            new (self) HapkeSurfaceScatterer{.opposition_amplitude = std::move(opposition_amplitude),
                                             .opposition_width     = std::move(opposition_width),
                                             .single_scat_albedo   = std::move(single_scat_albedo)};
          },
          "opposition_amplitude"_a,
          "opposition_width"_a,
          "single_scat_albedo"_a,
          R"(Create a Hapke surface scatterer.

Each parameter is the name of a property of the spectral surface field or of
the surface field.

Parameters
----------
opposition_amplitude : str
    Name of the amplitude of the opposition effect.
opposition_width : str
    Name of the angular width of the opposition effect.
single_scat_albedo : str
    Name of the single-scattering albedo of the surface particles, in [0, 1].)")
      .def_rw("opposition_amplitude",
              &HapkeSurfaceScatterer::opposition_amplitude,
              "Name of the amplitude of the opposition effect\n\n.. :class:`str`")
      .def_rw("opposition_width",
              &HapkeSurfaceScatterer::opposition_width,
              "Name of the angular width of the opposition effect\n\n.. :class:`str`")
      .def_rw("single_scat_albedo",
              &HapkeSurfaceScatterer::single_scat_albedo,
              "Name of the single-scattering albedo of the surface particles, in [0, 1]\n\n.. :class:`str`")
      .def_static(
          "brdf",
          [](Numeric mu_out,
             Numeric mu_in,
             Numeric azimuth,
             Numeric opposition_amplitude,
             Numeric opposition_width,
             Numeric single_scat_albedo) {
            const surface_scattering::HapkeBRDF brdf{.opposition_amplitude = opposition_amplitude,
                                                     .opposition_width     = opposition_width,
                                                     .single_scat_albedo   = single_scat_albedo};
            brdf.check();
            return brdf(mu_out, mu_in, azimuth);
          },
          "mu_out"_a,
          "mu_in"_a,
          "azimuth"_a,
          "opposition_amplitude"_a = surface_scattering::HapkeBRDF{}.opposition_amplitude,
          "opposition_width"_a     = surface_scattering::HapkeBRDF{}.opposition_width,
          "single_scat_albedo"_a   = surface_scattering::HapkeBRDF{}.single_scat_albedo,
          R"(The BRDF per steradian.

Parameters
----------
mu_out : float
    Cosine of the angle between the reflected ray and the surface normal, in (0, 1].
mu_in : float
    Cosine of the angle between the incoming ray and the surface normal, in (0, 1].
azimuth : float
    Azimuth of the reflected less that of the incoming propagation [rad],
    counterclockwise as seen from above.
opposition_amplitude : float
    The amplitude of the opposition effect.
opposition_width : float
    The angular width of the opposition effect.
single_scat_albedo : float
    The single-scattering albedo of the surface particles, in [0, 1].

Returns
-------
brdf : float
    The BRDF [1/sr].
)");
  model_interface(hss, "Compute bulk surface scattering properties for this Hapke model");
  hss.doc() = R"(Hapke (diffuse) surface scattering model.

The reflection of a soil of particles, brighter towards the illumination by
the opposition effect.  Only the intensity is reflected.

The parameters are properties of the :class:`~pyarts3.arts.SurfaceSpectralField`
or, if they do not depend on frequency, of the
:class:`~pyarts3.arts.SurfaceField`.  The model holds their names.  It fills
the diffuse BRDF and the complementary emissivity; the specular tensors are None.
)";
  generic_interface(hss);

  //
  // RPVSurfaceScatterer
  //
  py::class_<RPVSurfaceScatterer> rpv(m, "RPVSurfaceScatterer");
  rpv.def(py::init<>())
      .def(
          "__init__",
          [](RPVSurfaceScatterer* self, String rho0, String kappa, String asymmetry, String hotspot) {
            new (self) RPVSurfaceScatterer{.rho0      = std::move(rho0),
                                           .kappa     = std::move(kappa),
                                           .asymmetry = std::move(asymmetry),
                                           .hotspot   = std::move(hotspot)};
          },
          "rho0"_a,
          "kappa"_a,
          "asymmetry"_a,
          "hotspot"_a,
          R"(Create an RPV surface scatterer.

Each parameter is the name of a property of the spectral surface field or of
the surface field.

Parameters
----------
rho0 : str
    Name of the amplitude.
kappa : str
    Name of the Minnaert exponent.
asymmetry : str
    Name of the Henyey-Greenstein asymmetry parameter, in (-1, 1).
hotspot : str
    Name of the strength of the hot spot.)")
      .def_rw("rho0", &RPVSurfaceScatterer::rho0, "Name of the amplitude\n\n.. :class:`str`")
      .def_rw("kappa", &RPVSurfaceScatterer::kappa, "Name of the Minnaert exponent\n\n.. :class:`str`")
      .def_rw("asymmetry",
              &RPVSurfaceScatterer::asymmetry,
              "Name of the Henyey-Greenstein asymmetry parameter, in (-1, 1)\n\n.. :class:`str`")
      .def_rw("hotspot", &RPVSurfaceScatterer::hotspot, "Name of the strength of the hot spot\n\n.. :class:`str`")
      .def_static(
          "brdf",
          [](Numeric mu_out,
             Numeric mu_in,
             Numeric azimuth,
             Numeric rho0,
             Numeric kappa,
             Numeric asymmetry,
             Numeric hotspot) {
            const surface_scattering::RPVBRDF brdf{
                .rho0 = rho0, .kappa = kappa, .asymmetry = asymmetry, .hotspot = hotspot};
            brdf.check();
            return brdf(mu_out, mu_in, azimuth);
          },
          "mu_out"_a,
          "mu_in"_a,
          "azimuth"_a,
          "rho0"_a      = surface_scattering::RPVBRDF{}.rho0,
          "kappa"_a     = surface_scattering::RPVBRDF{}.kappa,
          "asymmetry"_a = surface_scattering::RPVBRDF{}.asymmetry,
          "hotspot"_a   = surface_scattering::RPVBRDF{}.hotspot,
          R"(The BRDF per steradian.

Parameters
----------
mu_out : float
    Cosine of the angle between the reflected ray and the surface normal, in (0, 1].
mu_in : float
    Cosine of the angle between the incoming ray and the surface normal, in (0, 1].
azimuth : float
    Azimuth of the reflected less that of the incoming propagation [rad],
    counterclockwise as seen from above.
rho0 : float
    The amplitude.
kappa : float
    The Minnaert exponent.
asymmetry : float
    The Henyey-Greenstein asymmetry parameter, in (-1, 1).
hotspot : float
    The strength of the hot spot.

Returns
-------
brdf : float
    The BRDF [1/sr].
)");
  model_interface(rpv, "Compute bulk surface scattering properties for this RPV model");
  rpv.doc() = R"(RPV (diffuse) surface scattering model.

The empirical reflection of land surfaces by Rahman, Pinty and Verstraete.
Only the intensity is reflected.

The parameters are properties of the :class:`~pyarts3.arts.SurfaceSpectralField`
or, if they do not depend on frequency, of the
:class:`~pyarts3.arts.SurfaceField`.  The model holds their names.  It fills
the diffuse BRDF and the complementary emissivity; the specular tensors are None.
)";
  generic_interface(rpv);

  //
  // RossLiSurfaceScatterer
  //
  py::class_<RossLiSurfaceScatterer> rls(m, "RossLiSurfaceScatterer");
  rls.def(py::init<>())
      .def(
          "__init__",
          [](RossLiSurfaceScatterer* self,
             String                  isotropic,
             String                  volumetric,
             String                  geometric,
             String                  hotspot_angle) {
            new (self) RossLiSurfaceScatterer{.isotropic     = std::move(isotropic),
                                              .volumetric    = std::move(volumetric),
                                              .geometric     = std::move(geometric),
                                              .hotspot_angle = std::move(hotspot_angle)};
          },
          "isotropic"_a,
          "volumetric"_a,
          "geometric"_a,
          "hotspot_angle"_a,
          R"(Create a Ross-Li surface scatterer.

Each parameter is the name of a property of the spectral surface field or of
the surface field.

Parameters
----------
isotropic : str
    Name of the weight of the isotropic kernel.
volumetric : str
    Name of the weight of the Ross-Thick volumetric kernel.
geometric : str
    Name of the weight of the Li-Sparse geometric kernel.
hotspot_angle : str
    Name of the angular width of the hot spot [deg].)")
      .def_rw("isotropic",
              &RossLiSurfaceScatterer::isotropic,
              "Name of the weight of the isotropic kernel\n\n.. :class:`str`")
      .def_rw("volumetric",
              &RossLiSurfaceScatterer::volumetric,
              "Name of the weight of the Ross-Thick volumetric kernel\n\n.. :class:`str`")
      .def_rw("geometric",
              &RossLiSurfaceScatterer::geometric,
              "Name of the weight of the Li-Sparse geometric kernel\n\n.. :class:`str`")
      .def_rw("hotspot_angle",
              &RossLiSurfaceScatterer::hotspot_angle,
              "Name of the angular width of the hot spot [deg]\n\n.. :class:`str`")
      .def_static(
          "brdf",
          [](Numeric mu_out,
             Numeric mu_in,
             Numeric azimuth,
             Numeric isotropic,
             Numeric volumetric,
             Numeric geometric,
             Numeric hotspot_angle) {
            const surface_scattering::RossLiBRDF brdf{.isotropic     = isotropic,
                                                      .volumetric    = volumetric,
                                                      .geometric     = geometric,
                                                      .hotspot_angle = hotspot_angle};
            brdf.check();
            return brdf(mu_out, mu_in, azimuth);
          },
          "mu_out"_a,
          "mu_in"_a,
          "azimuth"_a,
          "isotropic"_a     = surface_scattering::RossLiBRDF{}.isotropic,
          "volumetric"_a    = surface_scattering::RossLiBRDF{}.volumetric,
          "geometric"_a     = surface_scattering::RossLiBRDF{}.geometric,
          "hotspot_angle"_a = surface_scattering::RossLiBRDF{}.hotspot_angle,
          R"(The BRDF per steradian.

Parameters
----------
mu_out : float
    Cosine of the angle between the reflected ray and the surface normal, in (0, 1].
mu_in : float
    Cosine of the angle between the incoming ray and the surface normal, in (0, 1].
azimuth : float
    Azimuth of the reflected less that of the incoming propagation [rad],
    counterclockwise as seen from above.
isotropic : float
    The weight of the isotropic kernel.
volumetric : float
    The weight of the Ross-Thick volumetric kernel.
geometric : float
    The weight of the Li-Sparse geometric kernel.
hotspot_angle : float
    The angular width of the hot spot [deg].

Returns
-------
brdf : float
    The BRDF [1/sr].
)");
  model_interface(rls, "Compute bulk surface scattering properties for this Ross-Li model");
  rls.doc() = R"(Ross-Li (diffuse) surface scattering model.

The reflection of vegetation as a weighted sum of an isotropic, a volumetric
and a geometric kernel.  Only the intensity is reflected.

The parameters are properties of the :class:`~pyarts3.arts.SurfaceSpectralField`
or, if they do not depend on frequency, of the
:class:`~pyarts3.arts.SurfaceField`.  The model holds their names.  It fills
the diffuse BRDF and the complementary emissivity; the specular tensors are None.
)";
  generic_interface(rls);

  //
  // CoxMunkSurfaceScatterer
  //
  py::class_<CoxMunkSurfaceScatterer> cms(m, "CoxMunkSurfaceScatterer");
  cms.def(py::init<>())
      .def(
          "__init__",
          [](CoxMunkSurfaceScatterer* self,
             String                   wind_speed,
             String                   refractive_index,
             String                   refractive_index_imag,
             bool                     shadowing) {
            new (self) CoxMunkSurfaceScatterer{.wind_speed            = std::move(wind_speed),
                                               .refractive_index      = std::move(refractive_index),
                                               .refractive_index_imag = std::move(refractive_index_imag),
                                               .shadowing             = shadowing};
          },
          "wind_speed"_a,
          "refractive_index"_a,
          "refractive_index_imag"_a = "",
          "shadowing"_a             = true,
          R"(Create a Cox-Munk surface scatterer.

Each name is that of a property of the spectral surface field or of the
surface field.

Parameters
----------
wind_speed : str
    Name of the wind speed [m/s].
refractive_index : str
    Name of the (real part of the) refractive index of the water.
refractive_index_imag : str
    Name of the imaginary part of the refractive index of the water, which is
    positive if it absorbs.  Empty, there is none.
shadowing : bool
    Whether the facets of the surface shadow each other.
)")
      .def_rw("wind_speed", &CoxMunkSurfaceScatterer::wind_speed, "Name of the wind speed [m/s]\n\n.. :class:`str`")
      .def_rw("refractive_index",
              &CoxMunkSurfaceScatterer::refractive_index,
              "Name of the (real part of the) refractive index of the water\n\n.. :class:`str`")
      .def_rw("refractive_index_imag",
              &CoxMunkSurfaceScatterer::refractive_index_imag,
              "Name of the imaginary part of the refractive index of the water, or empty\n\n.. :class:`str`")
      .def_rw("shadowing",
              &CoxMunkSurfaceScatterer::shadowing,
              "Whether the facets of the surface shadow each other\n\n.. :class:`bool`")
      .def_static(
          "brdf",
          [](Numeric mu_out,
             Numeric mu_in,
             Numeric azimuth,
             Numeric wind_speed,
             Complex refractive_index,
             bool    shadowing) {
            const surface_scattering::CoxMunkBRDF brdf{
                .wind_speed = wind_speed, .refractive_index = refractive_index, .shadowing = shadowing};
            brdf.check();
            return brdf(mu_out, mu_in, azimuth);
          },
          "mu_out"_a,
          "mu_in"_a,
          "azimuth"_a,
          "wind_speed"_a       = surface_scattering::CoxMunkBRDF{}.wind_speed,
          "refractive_index"_a = surface_scattering::CoxMunkBRDF{}.refractive_index,
          "shadowing"_a        = surface_scattering::CoxMunkBRDF{}.shadowing,
          R"(The polarized BRDF per steradian.

The Stokes vectors are in the meridional bases of the two rays about the
surface normal.  The BRDF of the intensity is the first element.

Parameters
----------
mu_out : float
    Cosine of the angle between the reflected ray and the surface normal, in (0, 1].
mu_in : float
    Cosine of the angle between the incoming ray and the surface normal, in (0, 1].
azimuth : float
    Azimuth of the reflected less that of the incoming propagation [rad],
    counterclockwise as seen from above.
wind_speed : float
    The wind speed [m/s].
refractive_index : complex
    The refractive index of the water.
shadowing : bool
    Whether the facets of the surface shadow each other.

Returns
-------
brdf : Muelmat
    The BRDF [1/sr].
)");
  model_interface(cms, "Compute bulk surface scattering properties for this Cox-Munk model");
  cms.doc() = R"(Cox-Munk (diffuse) ocean surface scattering model.

The polarized reflection by the facets of a wind-roughened ocean, which are
mirrors with the slope distribution of Cox and Munk.

The wind speed and the refractive index are properties of the
:class:`~pyarts3.arts.SurfaceSpectralField` or, if they do not depend on
frequency, of the :class:`~pyarts3.arts.SurfaceField`.  The model holds their
names.  It fills the diffuse BRDF and the complementary emissivity; the
specular tensors are None.
)";
  generic_interface(cms);

  //
  // MapOfSurfaceScatteringModel
  //
  py::class_<MapOfSurfaceScatteringModel> mossm(m, "MapOfSurfaceScatteringModel");
  mossm.def(py::init<>())
      .def(
          "add",
          [](MapOfSurfaceScatteringModel&                      self,
             const std::string&                                name,
             const surface_scattering::SurfaceScatteringModel& model) { self.add(name, model); },
          "name"_a,
          "model"_a,
          "Insert or replace a named surface scattering model")
      .def(
          "__getitem__",
          [](const MapOfSurfaceScatteringModel& self,
             const std::string&                 name) -> const surface_scattering::SurfaceScatteringModel& {
            auto it = self.models.find(name);
            if (it == self.models.end()) throw py::key_error(name.c_str());
            return it->second;
          },
          py::rv_policy::reference_internal,
          "name"_a)
      .def(
          "__setitem__",
          [](MapOfSurfaceScatteringModel&                      self,
             const std::string&                                name,
             const surface_scattering::SurfaceScatteringModel& model) { self.models[name] = model; },
          "name"_a,
          "model"_a)
      .def(
          "__contains__",
          [](const MapOfSurfaceScatteringModel& self, const std::string& name) { return self.models.contains(name); },
          "name"_a)
      .def("__len__", [](const MapOfSurfaceScatteringModel& self) { return self.models.size(); })
      .def(
          "__iter__",
          [](const MapOfSurfaceScatteringModel& self) {
            return py::make_iterator(
                py::type<MapOfSurfaceScatteringModel>(), "mossm-iterator", self.models.begin(), self.models.end());
          },
          py::rv_policy::reference_internal)
      .def_rw(
          "weighting_option",
          &MapOfSurfaceScatteringModel::weighting_option,
          "Weighting option for combining multiple models: Maximum or Average\n\n.. :class:`~pyarts3.arts.MapOfSurfaceScatteringModel.Weighting`");
  model_interface(mossm, "Accumulate bulk surface scattering properties from all stored models");
  generic_interface(mossm);
  mossm.doc() = "Named map of surface scattering models";

  // Weighting enum for combining multiple models
  py::enum_<MapOfSurfaceScatteringModel::Weighting>(mossm, "Weighting")
      .value("Maximum",
             MapOfSurfaceScatteringModel::Weighting::Maximum,
             "Winner takes all: the model(s) with the largest surface mask value at the\n"
             "point get weight 1 (split equally on ties), all others 0.  All-zero masks\n"
             "give every model weight 1/N.")
      .value("Average",
             MapOfSurfaceScatteringModel::Weighting::Average,
             "Mask-weighted average: model weights are the surface mask values normalized\n"
             "to sum 1.  All-zero masks give all-zero weights (no scattering).");

} catch (std::exception& e) {
  throw std::runtime_error(std::format("DEV ERROR:\nCannot initialize surface scattering:\n{}", e.what()));
}

}  // namespace Python
