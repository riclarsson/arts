#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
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
         const Vector&               aa_scat_grid) {
        return self.get_surface_scattering_model_properties(
            surf_point, surf_spectral_field, lat, lon, f_grid, za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid);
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
    the surface field.  Values are expected in [0, 1]; values outside this
    range are clamped at runtime.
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
  fss.def(py::init<String, Numeric>(),
          "refractive_index"_a,
          "n1"_a = 1.0,
          R"(Create a Fresnel surface scatterer.

Parameters
----------
refractive_index : str
    Name of the refractive index of the surface (medium 2), a property of the
    spectral surface field or of the surface field.  Values must be positive.
n1 : float
    Refractive index of the medium the radiation propagates in (must be > 0).
)")
      .def_rw(
          "refractive_index",
          &FresnelSurfaceScatterer::refractive_index,
          "Name of the refractive index of the surface (medium 2) in the spectral surface field or the surface field\n\n.. :class:`str`")
      .def_rw("n1",
              &FresnelSurfaceScatterer::n1,
              "Refractive index of the medium the radiation propagates in\n\n.. :class:`~pyarts3.arts.Numeric`");
  model_interface(fss, "Compute bulk surface scattering properties for this Fresnel model");
  generic_interface(fss);
  fss.doc() = R"(Fresnel (specular) surface scattering model.

The refractive index of the surface (medium 2) is a property of the
:class:`~pyarts3.arts.SurfaceSpectralField` or, if it does not depend on
frequency, of the :class:`~pyarts3.arts.SurfaceField`.  The model holds its
name, and the refractive index ``n1`` of the incident medium (default 1.0).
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
    or of the surface field.  Values are expected in [0, 1]; values outside
    this range are clamped at runtime.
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
name.  The model fills the specular BRDF, ``diag(R, R, -R, -R)`` as in
:meth:`~pyarts3.workspace.Workspace.spectral_surf_reflFlatScalar` in the plane
of incidence, and the complementary emissivity; the diffuse tensors are None.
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

The reflectance is that of
:meth:`~pyarts3.workspace.Workspace.spectral_surf_reflTessem`, from the
temperature and the properties ``"wind speed"`` [m/s] and ``"salinity"``
[kg/kg] of the surface point.  The model fills the specular BRDF and the
complementary emissivity; the diffuse tensors are None.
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

The reflectance is that of
:meth:`~pyarts3.workspace.Workspace.spectral_surf_reflTelsem`, from the atlas
at the position of the surface point.  The model fills the specular BRDF and
the complementary emissivity; the diffuse tensors are None.
)";
  generic_interface(tls);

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
