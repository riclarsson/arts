#include <surface_scattering/empirical.h>
#include <surface_scattering/specular.h>
#include <workspace.h>

void telsem_atlasReadAscii(TelsemAtlas& telsem_atlas, const String& filename, const Index& month) {
  ARTS_TIME_REPORT
  telsem_read_ascii(filename, telsem_atlas, month);
}

void spectral_surf_reflTelsem(MuelmatVector&              spectral_surf_refl,
                              MuelmatMatrix&              spectral_surf_refl_jac,
                              const AscendingGrid&        freq_grid,
                              const SurfaceField&         surf_field,
                              const PropagationPathPoint& ray_point,
                              const JacobianTargets&      jac_targets,
                              const TelsemAtlas&          telsem_atlas,
                              const Numeric&              max_distance) try {
  ARTS_TIME_REPORT

  const Numeric      lat   = ray_point.latitude();
  const Numeric      lon   = ray_point.longitude();
  const SurfacePoint point = surf_field.at(lat, lon);

  const surface_scattering::SpecularReflection reflection(ray_point.los, point);

  spectral_surf_refl.resize(freq_grid.size());
  spectral_surf_refl_jac.resize(jac_targets.target_count(), freq_grid.size());
  spectral_surf_refl_jac = Muelmat{0.0};

  for (Size iv = 0; iv < freq_grid.size(); ++iv) {
    spectral_surf_refl[iv] = reflection(
        surface_scattering::telsem_reflectance(telsem_atlas, lat, lon, freq_grid[iv], reflection.angle, max_distance));
  }
}
ARTS_METHOD_ERROR_CATCH
