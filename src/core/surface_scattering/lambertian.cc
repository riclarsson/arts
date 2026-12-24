#include "lambertian.h"

#include <xml_io_base.h>

#include "rtepack.h"

namespace surface_scattering {

LambertianSurfaceScatterer::LambertianSurfaceScatterer(String reflectivity_) : reflectivity(std::move(reflectivity_)) {}

std::vector<String> LambertianSurfaceScatterer::parameters() const { return {reflectivity}; }

SurfaceDependence LambertianSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field(parameters(), surf_spectral_field), .azimuth = false};
}

SurfaceScatteringModelProperties LambertianSurfaceScatterer::get_surface_scattering_model_properties(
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
  // Only the intensity is reflected and emitted, alike in all directions: diag(r, 0, 0, 0) and the total less that
  const auto properties = [&](const Vector& reflectivities, const Numeric total) {
    SurfaceScatteringModelProperties out;
    auto&                            brdf = out.brdf_matrix_diffuse.emplace(
        f_grid.size(), za_inc_grid.size(), aa_inc_grid.size(), za_scat_grid.size(), aa_scat_grid.size());
    auto& emissivity = out.emissivity_vector_diffuse.emplace(f_grid.size(), za_scat_grid.size(), aa_scat_grid.size());

    for (Size iv = 0; iv < f_grid.size(); iv++) {
      Muelmat reflected{0.0}, emitted{0.0};
      reflected[0, 0] = reflectivities[iv];
      emitted[0, 0]   = total - reflectivities[iv];

      brdf[iv]       = reflected;
      emissivity[iv] = emitted;
    }
    return out;
  };

  const ModelParameter parameter =
      model_parameters(parameters(), surf_point, surf_spectral_field, f_grid, lat, lon).front();

  SurfaceScatteringModelProperties out = properties(reflectivities(parameter), 1.0);
  out.derivatives.resize(derivatives.size());
  for (Size k = 0; k < derivatives.size(); k++) {
    if (derivatives[k].key == parameter.key) out.derivatives[k] = properties(Vector(f_grid.size(), 1.0), 0.0);
  }
  return out;
}

std::ostream& operator<<(std::ostream& os, [[maybe_unused]] const LambertianSurfaceScatterer& s) {
  return os << "LambertianSurfaceScatterer";
}

}  // namespace surface_scattering

void xml_io_stream<surface_scattering::LambertianSurfaceScatterer>::write(
    std::ostream&                                         os,
    const surface_scattering::LambertianSurfaceScatterer& x,
    bofstream*                                            pbofs,
    std::string_view                                      name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.reflectivity, pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<surface_scattering::LambertianSurfaceScatterer>::read(
    std::istream& is, surface_scattering::LambertianSurfaceScatterer& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.reflectivity, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
