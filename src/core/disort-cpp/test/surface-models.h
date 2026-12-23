#pragma once

/* The surfaces of the DISORT and VDISORT tests, as surface models. */

#include <horizontal_surface.h>
#include <surf_field.h>

#include <algorithm>
#include <cmath>
#include <string>

namespace disort_test {
//! A frequency for the surfaces, which do not depend on it [Hz]
constexpr Numeric surface_frequency = 1e11;

struct lambertian {
  Numeric albedo{};
};

struct fresnel {
  Complex refractive_index{};
};

//! A surface of models with the same parameters everywhere, by default with no model and thus no surface
class model_surface {
 public:
  MapOfSurfaceScatteringModel models;
  SurfaceField                field;
  SurfaceSpectralField        spectral_field;

  model_surface() {
    models.weighting_option = MapOfSurfaceScatteringModel::Weighting::Average;
    field.ellipsoid         = {6.4e6, 6.4e6};
  }

  template <typename T> explicit model_surface(const T& model) : model_surface() { add(model, 1.0); }

  //! Two models with their fractions of the surface
  template <typename T, typename U>
  model_surface(const T& first, Numeric first_fraction, const U& second, Numeric second_fraction) : model_surface() {
    add(first, first_fraction);
    add(second, second_fraction);
  }

  //! Whether there is a surface
  explicit operator bool() const { return not models.models.empty(); }

  //! The surface as the solvers see it, for the directions |mu_out|
  [[nodiscard]] surface_scattering::HorizontalSurface into(const ConstVectorView& mu_out) const {
    Vector mu{mu_out};
    stdr::transform(mu, mu.begin(), [](const Numeric x) { return std::abs(x); });
    return {models, field, spectral_field, 0.0, 0.0, 1.0, mu};
  }

  //! The diffuse reflection of the intensity per steradian
  [[nodiscard]] Numeric brdf(Numeric mu_out, Numeric mu_in, Numeric azimuth) const {
    return into(Vector{mu_out}).reflection(surface_frequency, Vector{mu_in}, Vector{azimuth}).diffuse[0, 0, 0][0, 0];
  }

 private:
  String parameter(const std::string& name, Numeric value) {
    field[SurfacePropertyTag{name}] = value;
    return name;
  }

  void add(const std::string& name, const surface_scattering::SurfaceScatteringModel& model, Numeric fraction) {
    field[SurfacePropertyTag{name}] = fraction;
    models.add(name, model);
  }

  void add(const lambertian& x, Numeric fraction) {
    add("lambertian", surface_scattering::LambertianSurfaceScatterer(parameter("albedo", x.albedo)), fraction);
  }

  void add(const fresnel& x, Numeric fraction) {
    add("fresnel",
        surface_scattering::FresnelSurfaceScatterer(
            parameter("fresnel n", x.refractive_index.real()), 1.0, parameter("fresnel k", x.refractive_index.imag())),
        fraction);
  }

  void add(const surface_scattering::HapkeBRDF& x, Numeric fraction) {
    add("hapke",
        surface_scattering::HapkeSurfaceScatterer{.opposition_amplitude = parameter("hapke B0", x.opposition_amplitude),
                                                  .opposition_width     = parameter("hapke h", x.opposition_width),
                                                  .single_scat_albedo   = parameter("hapke w", x.single_scat_albedo)},
        fraction);
  }

  void add(const surface_scattering::RPVBRDF& x, Numeric fraction) {
    add("rpv",
        surface_scattering::RPVSurfaceScatterer{.rho0      = parameter("rpv rho0", x.rho0),
                                                .kappa     = parameter("rpv kappa", x.kappa),
                                                .asymmetry = parameter("rpv g", x.asymmetry),
                                                .hotspot   = parameter("rpv h", x.hotspot)},
        fraction);
  }

  void add(const surface_scattering::RossLiBRDF& x, Numeric fraction) {
    add("ross-li",
        surface_scattering::RossLiSurfaceScatterer{.isotropic     = parameter("ross-li iso", x.isotropic),
                                                   .volumetric    = parameter("ross-li vol", x.volumetric),
                                                   .geometric     = parameter("ross-li geo", x.geometric),
                                                   .hotspot_angle = parameter("ross-li hotspot", x.hotspot_angle)},
        fraction);
  }

  void add(const surface_scattering::CoxMunkBRDF& x, Numeric fraction) {
    add("cox-munk",
        surface_scattering::CoxMunkSurfaceScatterer{
            .wind_speed            = parameter("cox-munk wind speed", x.wind_speed),
            .refractive_index      = parameter("cox-munk n", x.refractive_index.real()),
            .refractive_index_imag = parameter("cox-munk k", x.refractive_index.imag()),
            .shadowing             = x.shadowing},
        fraction);
  }
};
}  // namespace disort_test
