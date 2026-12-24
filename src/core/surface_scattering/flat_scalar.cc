#include "flat_scalar.h"

#include <xml_io_base.h>

#include "rtepack.h"
#include "specular.h"

namespace surface_scattering {

FlatScalarSurfaceScatterer::FlatScalarSurfaceScatterer(String reflectivity_) : reflectivity(std::move(reflectivity_)) {}

std::vector<String> FlatScalarSurfaceScatterer::parameters() const { return {reflectivity}; }

SurfaceDependence FlatScalarSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field(parameters(), surf_spectral_field), .azimuth = false};
}

SurfaceScatteringModelProperties FlatScalarSurfaceScatterer::get_surface_scattering_model_properties(
    const SurfacePoint&         surf_point,
    const SurfaceSpectralField& surf_spectral_field,
    Numeric                     lat,
    Numeric                     lon,
    Numeric /*n_above*/,
    const AscendingGrid&                 f_grid,
    const Vector&                        za_inc_grid,
    const Vector&                        aa_inc_grid,
    const Vector&                        za_scat_grid,
    const Vector&                        aa_scat_grid,
    const std::vector<SurfaceParameter>& derivatives) const {
  const ModelParameter parameter =
      model_parameters(parameters(), surf_point, surf_spectral_field, f_grid, lat, lon).front();
  const Vector r = reflectivities(parameter);

  SpecularReflectance R{.values = MuelmatVector(f_grid.size()), .derivatives = {}};
  for (Size iv = 0; iv < f_grid.size(); iv++) R.values[iv] = rtepack::power_reflectance(r[iv]);

  R.derivatives.resize(derivatives.size());
  for (Size k = 0; k < derivatives.size(); k++) {
    if (derivatives[k].key != parameter.key) continue;
    R.derivatives[k].resize(f_grid.size());
    R.derivatives[k] = rtepack::power_reflectance(1.0);
  }

  // The same at all angles
  return specular_properties(
      [&R](Numeric) { return R; }, surf_point, za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid);
}

std::ostream& operator<<(std::ostream& os, [[maybe_unused]] const FlatScalarSurfaceScatterer& s) {
  return os << "FlatScalarSurfaceScatterer";
}

}  // namespace surface_scattering

using namespace surface_scattering;

void xml_io_stream<FlatScalarSurfaceScatterer>::write(std::ostream&                     os,
                                                      const FlatScalarSurfaceScatterer& x,
                                                      bofstream*                        pbofs,
                                                      std::string_view                  name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.reflectivity, pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<FlatScalarSurfaceScatterer>::read(std::istream&               is,
                                                     FlatScalarSurfaceScatterer& x,
                                                     bifstream*                  pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.reflectivity, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
