#include <surface_scattering/empirical.h>
#include <surface_scattering/specular.h>
#include <workspace.h>

void tessem_nnReadAscii(TessemNN& tessem_nn, const String& filename) {
  ARTS_TIME_REPORT
  tessem_read_ascii(filename, tessem_nn);
}

void spectral_surf_reflTessem(MuelmatVector&              spectral_surf_refl,
                              MuelmatMatrix&              spectral_surf_refl_jac,
                              const AscendingGrid&        freq_grid,
                              const SurfaceField&         surf_field,
                              const PropagationPathPoint& ray_point,
                              const JacobianTargets&      jac_targets,
                              const TessemNN&             tessem_neth,
                              const TessemNN&             tessem_netv) try {
  ARTS_TIME_REPORT

  const SurfacePoint point = surf_field.at(ray_point.latitude(), ray_point.longitude());

  std::vector<surface_scattering::SurfaceParameter> parameters;
  for (const auto& target : jac_targets.surf) parameters.push_back({.key = target.type, .d = target.d});

  const surface_scattering::SpecularReflection  reflection(ray_point.los, point);
  const surface_scattering::SpecularReflectance R =
      surface_scattering::tessem_reflectance(tessem_neth, tessem_netv, freq_grid, reflection.angle, point, parameters);

  spectral_surf_refl.resize(freq_grid.size());
  spectral_surf_refl_jac.resize(jac_targets.target_count(), freq_grid.size());
  spectral_surf_refl_jac = Muelmat{0.0};

  for (Size iv = 0; iv < freq_grid.size(); ++iv) {
    spectral_surf_refl[iv] = reflection(R.values[iv]);
    for (Size k = 0; k < parameters.size(); ++k) {
      if (not R.derivatives[k].empty())
        spectral_surf_refl_jac[jac_targets.surf[k].target_pos, iv] = reflection(R.derivatives[k][iv]);
    }
  }
}
ARTS_METHOD_ERROR_CATCH
