#include <arts_omp.h>
#include <geodetic.h>
#include <sun.h>
#include <sun_methods.h>
#include <surface_scattering/specular.h>
#include <surface_scattering/surface_parameter.h>
#include <workspace.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <optional>
#include <variant>
#include <vector>

#include "rtepack.h"

namespace {
void require_surface_scattering_init(const StokvecVector& spectral_rad,
                                     const StokvecMatrix& spectral_rad_jac,
                                     const Size           nf,
                                     const Size           nq) {
  if (spectral_rad.size() != nf or spectral_rad_jac.nrows() != static_cast<Index>(nf) or
      spectral_rad_jac.ncols() != static_cast<Index>(nq))
    arts::user_error(R"--(spectral_rad and spectral_rad_jac not initialised for surface scattering.

The *spectral_radSurfaceScattering* methods add to their outputs and require them to be
sized and zeroed first by *spectral_radSurfaceScatteringInit*.

Expected shapes ({}) and ({}, {}), got shapes {:B,} and {:B,}.)--",
                     nf,
                     nf,
                     nq,
                     spectral_rad.shape(),
                     spectral_rad_jac.shape());
}

//! The surface properties that are Jacobian targets, and how their values at a position depend on the model state
struct SurfaceParameters {
  std::vector<surface_scattering::SurfaceParameter> parameters;

  //! The state elements and their weights for each parameter, at each frequency or, for those of surf_field, just once
  std::vector<std::vector<FlatWeights>> weights;

  SurfaceParameters(const JacobianTargets&      jac_targets,
                    const SurfaceField&         surf_field,
                    const SurfaceSpectralField& surf_spectral_field,
                    const AscendingGrid&        freq_grid,
                    const Numeric               lat,
                    const Numeric               lon) {
    // By the stored values of each target or, for the data of a model, by those of its inputs, see jac_targetsFinalize
    SurfaceKeyedFlatWeights derivatives;
    for (const auto& target : jac_targets.surf) {
      parameters.push_back({.key = target.type, .d = target.d});
      std::ignore = surf_field.single_value(derivatives, target.type, lat, lon);
      jac_targets.state_weights(weights.emplace_back(1).front(), derivatives);
    }

    for (const auto& target : jac_targets.surf_spectral) {
      parameters.push_back({.key = target.type, .d = target.d});
      const SurfaceSpectralData& data   = surf_spectral_field[target.type];
      std::vector<FlatWeights>&  states = weights.emplace_back(freq_grid.size());
      for (Size iv = 0; iv < freq_grid.size(); iv++) {
        data.flat_weight(states[iv], freq_grid[iv], lat, lon);
        for (auto& state : states[iv]) state.first += static_cast<Index>(target.x_start);
      }
    }
  }

  [[nodiscard]] const FlatWeights& state_weights(const Size k, const Size iv) const {
    return weights[k].size() == 1 ? weights[k].front() : weights[k][iv];
  }
};

using SurfaceProperties = surface_scattering::SurfaceScatteringModelProperties;

//! A BRDF at each frequency from one incoming into the first outgoing direction, or nothing if it is missing
MuelmatVector at_directions(const std::optional<surface_scattering::BRDFMatrix>& brdf,
                            const Size                                           i_za = 0,
                            const Size                                           i_aa = 0) {
  return brdf ? MuelmatVector{(*brdf)[joker, i_za, i_aa, 0, 0]} : MuelmatVector{};
}

//! An emissivity at each frequency into the first outgoing direction, or nothing if it is missing
MuelmatVector at_directions(const std::optional<surface_scattering::EmissivityVector>& emissivity) {
  return emissivity ? MuelmatVector{(*emissivity)[joker, 0, 0]} : MuelmatVector{};
}

/** Adds what a surface makes of radiation, w * M * rad, and its derivatives
 *
 * The derivatives are those of the radiation, and those of M by the surface
 * properties that are Jacobian targets.
 *
 * @param properties The properties of the surface and their derivatives by surface.parameters
 * @param component  Gives M at each frequency from the properties or from a derivative of them, nothing for zero
 * @param rad        The radiation that comes in or from below, at each frequency
 * @param rad_jac    Its derivatives by the model state
 * @param w          A factor
 */
void add_surface_radiation(StokvecVector&                                                spectral_rad,
                           StokvecMatrix&                                                spectral_rad_jac,
                           const SurfaceParameters&                                      surface,
                           const SurfaceProperties&                                      properties,
                           const std::function<MuelmatVector(const SurfaceProperties&)>& component,
                           const StokvecConstVectorView&                                 rad,
                           const StokvecConstMatrixView&                                 rad_jac,
                           const Numeric                                                 w = 1.0) {
  const MuelmatVector        M = component(properties);
  std::vector<MuelmatVector> dM(properties.derivatives.size());
  stdr::transform(properties.derivatives, dM.begin(), component);

#pragma omp parallel for if (not arts_omp_in_parallel())
  for (Size iv = 0; iv < spectral_rad.size(); iv++) {
    if (not M.empty()) {
      const Muelmat wM  = w * M[iv];
      spectral_rad[iv] += wM * rad[iv];
      for (Index ix = 0; ix < spectral_rad_jac.ncols(); ix++) spectral_rad_jac[iv, ix] += wM * rad_jac[iv, ix];
    }

    for (Size k = 0; k < dM.size(); k++) {
      if (dM[k].empty()) continue;
      const Stokvec drad = w * (dM[k][iv] * rad[iv]);
      for (const auto& [ix, weight] : surface.state_weights(k, iv)) spectral_rad_jac[iv, ix] += weight * drad;
    }
  }
}

//! The value of a parameter of a surface model: by position, the same everywhere, or by frequency and position
using SurfaceValue = Generic<const GeodeticField2, const Numeric, const SpectralGeodeticField3>;

/** Sets a property in the surface field that its data is for
 *
 * A model finds a parameter in only one of the fields, so the other one must not keep an earlier value.
 */
template <typename T>
void set_property(SurfaceField& surf_field, SurfaceSpectralField& surf_spectral_field, const String& name, T data) {
  const SurfacePropertyTag         grey{name};
  const SurfaceSpectralPropertyTag spectral{name};

  if constexpr (std::same_as<T, SpectralGeodeticField3> or std::same_as<T, IrregularSpectralSphericalData2> or
                std::same_as<T, SurfaceSpectralData>) {
    surf_spectral_field[spectral] = std::move(data);
    surf_field.props.erase(grey);
  } else {
    surf_field[grey] = std::move(data);
    surf_spectral_field.props.erase(spectral);
  }
}

//! Sets the parameters of the surface model of a name, as properties that are named by the model and the parameter
struct SurfaceParameterSetter {
  SurfaceField&         surf_field;
  SurfaceSpectralField& surf_spectral_field;
  const String&         model;

  //! Returns the name of the property
  String operator()(const std::string_view parameter, const SurfaceValue& value) const {
    const String property = arts::format("{} {}", model, parameter);
    std::visit([&](const auto& x) { set_property(surf_field, surf_spectral_field, property, *x); }, value);
    return property;
  }
};
}  // namespace

void surf_modelsAddLambertian(MapOfSurfaceScatteringModel& surf_models,
                              SurfaceField&                surf_field,
                              SurfaceSpectralField&        surf_spectral_field,
                              const String&                name,
                              const SurfaceValue           reflectivity) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name, LambertianSurfaceScatterer{set("reflectivity", reflectivity)});
}

void surf_modelsAddFlatScalar(MapOfSurfaceScatteringModel& surf_models,
                              SurfaceField&                surf_field,
                              SurfaceSpectralField&        surf_spectral_field,
                              const String&                name,
                              const SurfaceValue           reflectivity) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name, FlatScalarSurfaceScatterer{set("reflectivity", reflectivity)});
}

void surf_modelsAddFresnel(MapOfSurfaceScatteringModel& surf_models,
                           SurfaceField&                surf_field,
                           SurfaceSpectralField&        surf_spectral_field,
                           const String&                name,
                           const SurfaceValue           refractive_index,
                           const SurfaceValue           refractive_index_imag) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name,
                  FresnelSurfaceScatterer{set("refractive index", refractive_index),
                                          std::nullopt,
                                          set("refractive index imag", refractive_index_imag)});
}

void surf_modelsAddCoxMunk(MapOfSurfaceScatteringModel& surf_models,
                           SurfaceField&                surf_field,
                           SurfaceSpectralField&        surf_spectral_field,
                           const String&                name,
                           const SurfaceValue           wind_speed,
                           const SurfaceValue           refractive_index,
                           const SurfaceValue           refractive_index_imag) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(
      name,
      CoxMunkSurfaceScatterer{.wind_speed            = set("wind speed", wind_speed),
                              .refractive_index      = set("refractive index", refractive_index),
                              .refractive_index_imag = set("refractive index imag", refractive_index_imag)});
}

void surf_modelsAddHapke(MapOfSurfaceScatteringModel& surf_models,
                         SurfaceField&                surf_field,
                         SurfaceSpectralField&        surf_spectral_field,
                         const String&                name,
                         const SurfaceValue           opposition_amplitude,
                         const SurfaceValue           opposition_width,
                         const SurfaceValue           single_scat_albedo) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name,
                  HapkeSurfaceScatterer{.opposition_amplitude = set("opposition amplitude", opposition_amplitude),
                                        .opposition_width     = set("opposition width", opposition_width),
                                        .single_scat_albedo   = set("single scat albedo", single_scat_albedo)});
}

void surf_modelsAddRPV(MapOfSurfaceScatteringModel& surf_models,
                       SurfaceField&                surf_field,
                       SurfaceSpectralField&        surf_spectral_field,
                       const String&                name,
                       const SurfaceValue           rho0,
                       const SurfaceValue           kappa,
                       const SurfaceValue           asymmetry,
                       const SurfaceValue           hotspot) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name,
                  RPVSurfaceScatterer{.rho0      = set("rho0", rho0),
                                      .kappa     = set("kappa", kappa),
                                      .asymmetry = set("asymmetry", asymmetry),
                                      .hotspot   = set("hotspot", hotspot)});
}

void surf_modelsAddRossLi(MapOfSurfaceScatteringModel& surf_models,
                          SurfaceField&                surf_field,
                          SurfaceSpectralField&        surf_spectral_field,
                          const String&                name,
                          const SurfaceValue           isotropic,
                          const SurfaceValue           volumetric,
                          const SurfaceValue           geometric,
                          const SurfaceValue           hotspot_angle) {
  ARTS_TIME_REPORT

  const SurfaceParameterSetter set{surf_field, surf_spectral_field, name};

  surf_models.add(name,
                  RossLiSurfaceScatterer{.isotropic     = set("isotropic", isotropic),
                                         .volumetric    = set("volumetric", volumetric),
                                         .geometric     = set("geometric", geometric),
                                         .hotspot_angle = set("hotspot angle", hotspot_angle)});
}

void surf_fieldRead(SurfaceField&                      surf_field,
                    SurfaceSpectralField&              surf_spectral_field,
                    const MapOfSurfaceScatteringModel& surf_models,
                    const String&                      basename) {
  ARTS_TIME_REPORT

  const String        base = complete_basename(basename);
  std::vector<String> missing;
  bool                any_file = false;

  const auto has_file = [&](String& filename, const String& name) {
    filename         = arts::format("{}{}.xml", base, name);
    const bool found = find_xml_file_existence(filename);
    if (not found) missing.push_back(filename);
    any_file = any_file or found;
    return found;
  };

  String filename;

  // The temperature and the elevation do not depend on frequency
  for (const SurfaceKey key : enumtyps::SurfaceKeyTypes) {
    if (not has_file(filename, arts::format("{}", key))) continue;

    std::variant<Numeric, GeodeticField2, IrregularSphericalData2, SurfaceData> data;
    xml_read_from_file_any(filename, data);
    std::visit([&](auto& x) { surf_field[key] = std::move(x); }, data);
  }

  for (const String& name : surf_models.parameters()) {
    if (not has_file(filename, name)) continue;

    std::variant<Numeric,
                 GeodeticField2,
                 IrregularSphericalData2,
                 SurfaceData,
                 SpectralGeodeticField3,
                 IrregularSpectralSphericalData2,
                 SurfaceSpectralData>
        data;
    xml_read_from_file_any(filename, data);
    std::visit([&](auto& x) { set_property(surf_field, surf_spectral_field, name, std::move(x)); }, data);
  }

  if (not any_file)
    arts::user_error("There are no surface files for the basename \"{}\", none of:\n{:n}", basename, missing);
}

void spectral_radSurfaceDepolarization(StokvecVector&              spectral_rad,
                                       StokvecMatrix&              spectral_rad_jac,
                                       const AscendingGrid&        freq_grid,
                                       const SurfaceSpectralField& surf_spectral_field,
                                       const JacobianTargets&      jac_targets,
                                       const PropagationPathPoint& ray_point) try {
  ARTS_TIME_REPORT

  const SurfaceSpectralPropertyTag key{"depolarization factor"};

  const Size nf = freq_grid.size();
  const Size nx = jac_targets.x_size();
  if (spectral_rad.size() != nf or spectral_rad_jac.nrows() != static_cast<Index>(nf) or
      spectral_rad_jac.ncols() != static_cast<Index>(nx))
    arts::user_error(
        "*spectral_rad* has {} and *spectral_rad_jac* {:B,} values, but there are {} frequencies and {} "
        "model state elements",
        spectral_rad.size(),
        spectral_rad_jac.shape(),
        nf,
        nx);

  const Numeric lat         = ray_point.latitude();
  const Numeric lon         = ray_point.longitude();
  const auto&   data        = surf_spectral_field[key];
  const Vector  depolarized = data.at(freq_grid, lat, lon);

  // The linear polarization leaving the surface is scaled by one minus the factor
  for (Size iv = 0; iv < nf; iv++) {
    const Numeric scale = 1.0 - depolarized[iv];
    for (Size ix = 0; ix < nx; ix++) {
      spectral_rad_jac[iv, ix].Q() *= scale;
      spectral_rad_jac[iv, ix].U() *= scale;
    }
  }

  // The derivative by the factor at a frequency is -(Q, U), mapped to the state by the weights at that frequency
  std::vector<std::pair<Index, Numeric>> weights;
  for (const auto& target : jac_targets.surf_spectral) {
    if (target.type != key) continue;
    for (Size iv = 0; iv < nf; iv++) {
      data.flat_weight(weights, freq_grid[iv], lat, lon);
      for (const auto& [j, w] : weights)
        spectral_rad_jac[iv, target.x_start + j] += w * Stokvec{0.0, -spectral_rad[iv].Q(), -spectral_rad[iv].U(), 0.0};
    }
  }

  for (Size iv = 0; iv < nf; iv++) {
    spectral_rad[iv].Q() *= 1.0 - depolarized[iv];
    spectral_rad[iv].U() *= 1.0 - depolarized[iv];
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceScatteringInit(StokvecVector&         spectral_rad,
                                       StokvecMatrix&         spectral_rad_jac,
                                       const AscendingGrid&   freq_grid,
                                       const JacobianTargets& jac_targets) try {
  ARTS_TIME_REPORT

  const Size nf = freq_grid.size();
  const Size nq = jac_targets.x_size();

  spectral_rad.resize(nf);
  spectral_rad = 0.0;

  spectral_rad_jac.resize(nf, nq);
  spectral_rad_jac = Stokvec{0.0, 0.0, 0.0, 0.0};
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceScatteringDiffuse(const Workspace&                   ws,
                                          StokvecVector&                     spectral_rad,
                                          StokvecMatrix&                     spectral_rad_jac,
                                          const AscendingGrid&               freq_grid,
                                          const AtmField&                    atm_field,
                                          const SurfaceField&                surf_field,
                                          const SubsurfaceField&             subsurf_field,
                                          const SurfaceSpectralField&        surf_spectral_field,
                                          const MapOfSurfaceScatteringModel& surf_models,
                                          const JacobianTargets&             jac_targets,
                                          const PropagationPathPoint&        ray_point,
                                          const ArrayOfSun&                  suns,
                                          const ZenGrid&                     zen_grid,
                                          const AziGrid&                     az_grid,
                                          const Vector&                      zen_grid_weights,
                                          const Vector&                      az_grid_weights,
                                          const Agenda&                      spectral_rad_incoming_agenda,
                                          const Agenda&                      spectral_rad_closed_surf_agenda,
                                          const Index&                       exclude_suns) try {
  ARTS_TIME_REPORT

  if (surf_field.bad_ellipsoid())
    arts::user_error("Surface field not properly set up - bad reference ellipsoid: {:B,}", surf_field.ellipsoid);

  const Size nf = freq_grid.size();
  const Size nq = jac_targets.x_size();

  require_surface_scattering_init(spectral_rad, spectral_rad_jac, nf, nq);

  if (zen_grid_weights.size() != zen_grid.size())
    arts::user_error(
        "zen_grid_weights has {} entries but zen_grid has {} — the weights "
        "must be given per quadrature zenith angle.",
        zen_grid_weights.size(),
        zen_grid.size());
  if (az_grid_weights.size() != az_grid.size())
    arts::user_error(
        "az_grid_weights has {} entries but az_grid has {} — the weights "
        "must be given per quadrature azimuth angle.",
        az_grid_weights.size(),
        az_grid.size());

  const Vector       za_out     = {ray_point.los[0]};
  const Vector       aa_out     = {ray_point.los[1]};
  const SurfacePoint surf_point = surf_field.at(ray_point.pos[1], ray_point.pos[2]);

  // get the emissivity matrix and BRDF matrix, which are members of surface_props
  const SurfaceParameters surface(
      jac_targets, surf_field, surf_spectral_field, freq_grid, ray_point.latitude(), ray_point.longitude());
  const SurfaceProperties surface_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                              surf_spectral_field,
                                                                                              ray_point.latitude(),
                                                                                              ray_point.longitude(),
                                                                                              ray_point.nreal,
                                                                                              freq_grid,
                                                                                              zen_grid,
                                                                                              az_grid,
                                                                                              za_out,
                                                                                              aa_out,
                                                                                              surface.parameters);

  // get the subsurface emission
  StokvecVector spectral_rad_surface;
  StokvecMatrix spectral_rad_jac_surface;
  spectral_rad_surf_agendaExecute(ws,
                                  spectral_rad_surface,
                                  spectral_rad_jac_surface,
                                  freq_grid,
                                  jac_targets,
                                  ray_point,
                                  surf_field,
                                  subsurf_field,
                                  spectral_rad_closed_surf_agenda);

  // The surface normal is stored with the outward direction at za = 180, so its
  // ECEF image points inward; an incoming direction is visible when it opposes
  // that inward vector, i.e. when the dot product with it is negative.  This is
  // the same horizon visibility test as in spectral_radSurfaceScatteringDiffuseDirect,
  // applied per quadrature direction: directions below the horizon defined by
  // the actual surface normal contribute hard-zero (no error), emission remains.
  // Not a structured binding, which older compilers cannot capture in the parallel loop below.
  const Vector3 ecef_normal = geodetic_los2ecef(ray_point.pos, surf_point.normal, surf_field.ellipsoid).second;

  // get the incoming radiation
  StokvecTensor3 spectral_rad_incoming(zen_grid.size(), az_grid.size(), freq_grid.size());
  StokvecTensor4 spectral_rad_incoming_jac(zen_grid.size(), az_grid.size(), freq_grid.size(), jac_targets.x_size());
  StokvecVector  spectral_rad_incoming_temp;
  StokvecMatrix  spectral_rad_incoming_jac_temp;
  Workspace      lws{WorkspaceInitialization::Empty};
  String         error{};

  // Every direction is a full trace of the incoming path, and the skipped
  // directions make the work uneven, hence the dynamic schedule.
#pragma omp parallel for if (arts_omp_parallel()) collapse(2) schedule(dynamic) \
    firstprivate(spectral_rad_incoming_temp, spectral_rad_incoming_jac_temp, lws)
  for (Size j = 0; j < zen_grid.size(); j++) {
    for (Size k = 0; k < az_grid.size(); k++) {
      try {
        const Vector2 los_incoming = {zen_grid[j], az_grid[k]};

        const auto [_, ecef_los_in] = geodetic_los2ecef(ray_point.pos, los_incoming, surf_field.ellipsoid);
        if (dot(ecef_los_in, ecef_normal) >= 0.0) continue;  // Below the tilted horizon: zero contribution

        // A quadrature direction that contains a sun carries the solar beam, which
        // the *spectral_radSurfaceScattering*Direct methods add separately as a
        // delta beam.  Counting it here as well double counts the sun and smears the
        // disc over the whole cell, so drop the direction when the caller declares
        // that the beams are handled elsewhere (the ARTS 2 iySurfaceLambertian
        // suns_do gate).  The entry stays zero, so the accumulation loops are
        // untouched; the trace is skipped, so this is also cheaper.
        if (exclude_suns) {
          bool sun_in_los = false;
          for (const auto& sun : suns) {
            if (hit_sun(sun, ray_point.pos, los_incoming, surf_field.ellipsoid).second) {
              sun_in_los = true;
              break;
            }
          }
          if (sun_in_los) continue;
        }

        lws = spectral_rad_incoming_agendaExecute(ws,
                                                  spectral_rad_incoming_temp,
                                                  spectral_rad_incoming_jac_temp,
                                                  freq_grid,
                                                  jac_targets,
                                                  ray_point.pos,
                                                  los_incoming,
                                                  atm_field,
                                                  surf_field,
                                                  subsurf_field,
                                                  spectral_rad_incoming_agenda,
                                                  &lws);

        spectral_rad_incoming[j, k, joker]            = spectral_rad_incoming_temp;
        spectral_rad_incoming_jac[j, k, joker, joker] = spectral_rad_incoming_jac_temp;
      } catch (std::exception& e) {
#pragma omp critical
        error = e.what();
      }
    }
  }

  if (not error.empty()) arts::user_error(error);

  // integrate over the incoming directions to get the scattered upward radiation
  for (Size i_za = 0; i_za < zen_grid.size(); i_za++) {
    for (Size i_aa = 0; i_aa < az_grid.size(); i_aa++) {
      add_surface_radiation(
          spectral_rad,
          spectral_rad_jac,
          surface,
          surface_props,
          [&](const SurfaceProperties& x) { return at_directions(x.brdf_matrix_diffuse, i_za, i_aa); },
          spectral_rad_incoming[i_za, i_aa],
          spectral_rad_incoming_jac[i_za, i_aa],
          zen_grid_weights[i_za] * az_grid_weights[i_aa]);
    }
  }

  // and the upward emission
  add_surface_radiation(
      spectral_rad,
      spectral_rad_jac,
      surface,
      surface_props,
      [](const SurfaceProperties& x) { return at_directions(x.emissivity_vector_diffuse); },
      spectral_rad_surface,
      spectral_rad_jac_surface);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceScatteringSpecular(const Workspace&                   ws,
                                           StokvecVector&                     spectral_rad,
                                           StokvecMatrix&                     spectral_rad_jac,
                                           const AscendingGrid&               freq_grid,
                                           const AtmField&                    atm_field,
                                           const SurfaceField&                surf_field,
                                           const SubsurfaceField&             subsurf_field,
                                           const SurfaceSpectralField&        surf_spectral_field,
                                           const MapOfSurfaceScatteringModel& surf_models,
                                           const JacobianTargets&             jac_targets,
                                           const PropagationPathPoint&        ray_point,
                                           const ArrayOfSun&                  suns,
                                           const Agenda&                      spectral_rad_incoming_agenda,
                                           const Agenda&                      spectral_rad_closed_surf_agenda,
                                           const Index&                       exclude_suns,
                                           const Index&                       specular_only) try {
  ARTS_TIME_REPORT

  if (surf_field.bad_ellipsoid())
    arts::user_error("Surface field not properly set up - bad reference ellipsoid: {:B,}", surf_field.ellipsoid);

  const Size nf = freq_grid.size();
  const Size nq = jac_targets.x_size();

  require_surface_scattering_init(spectral_rad, spectral_rad_jac, nf, nq);

  const SurfacePoint surf_point = surf_field.at(ray_point.pos[1], ray_point.pos[2]);

  // Incoming direction is the mirror reflection of the outgoing direction
  // about the local surface normal
  const Vector2 los_in = surface_scattering::mirror_los(ray_point.los, surf_point);

  // Sun-beam exclusion, the same geometric disc test as the first gate of
  // spectral_radSurfaceScatteringSpecularDirect.  When the caller chains that
  // method, the sun in the mirror direction is added there as a delta beam;
  // tracing it here as well counts it twice.  The emission term is unaffected.
  bool sun_in_mirror = false;
  if (exclude_suns) {
    for (const auto& sun : suns) {
      if (hit_sun(sun, ray_point.pos, los_in, surf_field.ellipsoid).second) {
        sun_in_mirror = true;
        break;
      }
    }
  }

  // get the emissivity vector and BRDF matrix at the exact (single)
  // incident and outgoing directions
  const Vector za_in{los_in[0]};
  const Vector aa_in{los_in[1]};
  const Vector za_out{ray_point.los[0]};
  const Vector aa_out{ray_point.los[1]};

  const SurfaceParameters surface(
      jac_targets, surf_field, surf_spectral_field, freq_grid, ray_point.latitude(), ray_point.longitude());
  const SurfaceProperties surface_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                              surf_spectral_field,
                                                                                              ray_point.latitude(),
                                                                                              ray_point.longitude(),
                                                                                              ray_point.nreal,
                                                                                              freq_grid,
                                                                                              za_in,
                                                                                              aa_in,
                                                                                              za_out,
                                                                                              aa_out,
                                                                                              surface.parameters);

  if (specular_only and surface_props.brdf_matrix_diffuse)
    arts::user_error(
        "The surface at latitude {} and longitude {} is not only specular, so its diffuse reflection and emission "
        "would be missing.",
        ray_point.latitude(),
        ray_point.longitude());

  // get the subsurface emission
  StokvecVector spectral_rad_surface;
  StokvecMatrix spectral_rad_jac_surface;
  spectral_rad_surf_agendaExecute(ws,
                                  spectral_rad_surface,
                                  spectral_rad_jac_surface,
                                  freq_grid,
                                  jac_targets,
                                  ray_point,
                                  surf_field,
                                  subsurf_field,
                                  spectral_rad_closed_surf_agenda);

  // the reflected radiation from the single specular direction, unless the
  // direction is gated off by the sun-beam exclusion
  if (not sun_in_mirror) {
    StokvecVector spectral_rad_incoming;
    StokvecMatrix spectral_rad_incoming_jac;
    spectral_rad_incoming_agendaExecute(ws,
                                        spectral_rad_incoming,
                                        spectral_rad_incoming_jac,
                                        freq_grid,
                                        jac_targets,
                                        ray_point.pos,
                                        los_in,
                                        atm_field,
                                        surf_field,
                                        subsurf_field,
                                        spectral_rad_incoming_agenda);

    add_surface_radiation(
        spectral_rad,
        spectral_rad_jac,
        surface,
        surface_props,
        [](const SurfaceProperties& x) { return at_directions(x.brdf_matrix_specular); },
        spectral_rad_incoming,
        spectral_rad_incoming_jac);
  }

  // and the upward emission
  add_surface_radiation(
      spectral_rad,
      spectral_rad_jac,
      surface,
      surface_props,
      [](const SurfaceProperties& x) { return at_directions(x.emissivity_vector_specular); },
      spectral_rad_surface,
      spectral_rad_jac_surface);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceScatteringSpecularDirect(const Workspace&                   ws,
                                                 StokvecVector&                     spectral_rad,
                                                 StokvecMatrix&                     spectral_rad_jac,
                                                 const AscendingGrid&               freq_grid,
                                                 const AtmField&                    atm_field,
                                                 const SurfaceField&                surf_field,
                                                 const SubsurfaceField&             subsurf_field,
                                                 const SurfaceSpectralField&        surf_spectral_field,
                                                 const MapOfSurfaceScatteringModel& surf_models,
                                                 const JacobianTargets&             jac_targets,
                                                 const PropagationPathPoint&        ray_point,
                                                 const ArrayOfSun&                  suns,
                                                 const Agenda&                      ray_path_obs_agenda,
                                                 const Agenda&                      spectral_rad_incoming_agenda,
                                                 const Agenda&                      spectral_rad_closed_surf_agenda,
                                                 const Numeric&                     angle_cut,
                                                 const Index&                       refinement,
                                                 const Index&                       include_emission) try {
  ARTS_TIME_REPORT

  if (surf_field.bad_ellipsoid())
    arts::user_error("Surface field not properly set up - bad reference ellipsoid: {:B,}", surf_field.ellipsoid);

  const Size nf = freq_grid.size();
  const Size nq = jac_targets.x_size();

  require_surface_scattering_init(spectral_rad, spectral_rad_jac, nf, nq);

  const SurfacePoint surf_point = surf_field.at(ray_point.pos[1], ray_point.pos[2]);

  // Glint direction: the mirror reflection of the outgoing (ray) direction about
  // the local surface normal.  It is stored as the looking direction towards the
  // beam source that mirrors into the ray direction, i.e. directly comparable
  // with sun_geometric_los and the obs_los of spectral_rad_incoming_agenda.
  const Vector2 los_spec = surface_scattering::mirror_los(ray_point.los, surf_point);

  // Single outgoing (ray) direction; the incoming directions are the sun beams
  const Vector za_out{ray_point.los[0]};
  const Vector aa_out{ray_point.los[1]};

  // ECEF image of the glint direction, used for the refractive disc re-test
  const auto [_, ecef_los_spec] = geodetic_los2ecef(ray_point.pos, los_spec, surf_field.ellipsoid);

  const SurfaceParameters surface(
      jac_targets, surf_field, surf_spectral_field, freq_grid, ray_point.latitude(), ray_point.longitude());

  // One delta-function beam per sun, contributions summed; no suns means no
  // scattered term at all
  for (const auto& sun : suns) {
    // Solar disc test on the glint direction: the sun contributes only if the
    // specular direction falls inside the disc, i.e. beta <= alpha with alpha
    // the angular radius of the sun at the point.  This gate subsumes the
    // horizon gate: a sun on the far side of the (possibly tilted) surface
    // normal can never satisfy beta <= alpha.
    const auto [beta, hit] = hit_sun(sun, ray_point.pos, los_spec, surf_field.ellipsoid);
    if (not hit) continue;

    // Refraction-aware beam direction via the observer agenda
    const Vector2 los_in =
        sun_refractive_los(ws, sun, ray_point.pos, surf_field, ray_path_obs_agenda, angle_cut, refinement);

    // Disc re-test on the refracted LOS against the glint direction
    const Numeric alpha          = std::asin(std::sqrt(sun.sin_alpha_squared(ray_point.pos, surf_field.ellipsoid)));
    const auto [__, ecef_los_in] = geodetic_los2ecef(ray_point.pos, los_in, surf_field.ellipsoid);
    const Numeric beta_ref       = std::acos(std::clamp(dot(ecef_los_spec, ecef_los_in), -1.0, 1.0));
    if (beta_ref > alpha) continue;

    const Vector za_in{los_in[0]};
    const Vector aa_in{los_in[1]};

    const SurfaceProperties sun_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                            surf_spectral_field,
                                                                                            ray_point.latitude(),
                                                                                            ray_point.longitude(),
                                                                                            ray_point.nreal,
                                                                                            freq_grid,
                                                                                            za_in,
                                                                                            aa_in,
                                                                                            za_out,
                                                                                            aa_out,
                                                                                            surface.parameters);

    // get the incoming radiation from this single beam direction
    StokvecVector spectral_rad_incoming;
    StokvecMatrix spectral_rad_incoming_jac;
    spectral_rad_incoming_agendaExecute(ws,
                                        spectral_rad_incoming,
                                        spectral_rad_incoming_jac,
                                        freq_grid,
                                        jac_targets,
                                        ray_point.pos,
                                        los_in,
                                        atm_field,
                                        surf_field,
                                        subsurf_field,
                                        spectral_rad_incoming_agenda);

    // No quadrature weights: the beam radiance is delta-weighted; radiance is
    // conserved by specular reflection so BRDF * I_in is the exact normalisation
    add_surface_radiation(
        spectral_rad,
        spectral_rad_jac,
        surface,
        sun_props,
        [](const SurfaceProperties& x) { return at_directions(x.brdf_matrix_specular); },
        spectral_rad_incoming,
        spectral_rad_incoming_jac);
  }

  // Sub-surface emission with the specular emissivity.  The whole term is
  // skipped when include_emission is 0: a chain that also runs
  // spectral_radSurfaceScatteringSpecular already adds it exactly once there,
  // and adding it here as well would double count it.
  if (include_emission) {
    // The specular emissivity depends only on the outgoing direction, so it is
    // evaluated once here with a dummy incidence for the emission term
    const SurfaceProperties emission_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                                 surf_spectral_field,
                                                                                                 ray_point.latitude(),
                                                                                                 ray_point.longitude(),
                                                                                                 ray_point.nreal,
                                                                                                 freq_grid,
                                                                                                 Vector{0.0},
                                                                                                 Vector{0.0},
                                                                                                 za_out,
                                                                                                 aa_out,
                                                                                                 surface.parameters);

    // get the subsurface emission
    StokvecVector spectral_rad_surface;
    StokvecMatrix spectral_rad_jac_surface;
    spectral_rad_surf_agendaExecute(ws,
                                    spectral_rad_surface,
                                    spectral_rad_jac_surface,
                                    freq_grid,
                                    jac_targets,
                                    ray_point,
                                    surf_field,
                                    subsurf_field,
                                    spectral_rad_closed_surf_agenda);

    add_surface_radiation(
        spectral_rad,
        spectral_rad_jac,
        surface,
        emission_props,
        [](const SurfaceProperties& x) { return at_directions(x.emissivity_vector_specular); },
        spectral_rad_surface,
        spectral_rad_jac_surface);
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceScatteringDiffuseDirect(const Workspace&                   ws,
                                                StokvecVector&                     spectral_rad,
                                                StokvecMatrix&                     spectral_rad_jac,
                                                const AscendingGrid&               freq_grid,
                                                const AtmField&                    atm_field,
                                                const SurfaceField&                surf_field,
                                                const SubsurfaceField&             subsurf_field,
                                                const SurfaceSpectralField&        surf_spectral_field,
                                                const MapOfSurfaceScatteringModel& surf_models,
                                                const JacobianTargets&             jac_targets,
                                                const PropagationPathPoint&        ray_point,
                                                const ArrayOfSun&                  suns,
                                                const Agenda&                      ray_path_obs_agenda,
                                                const Agenda&                      spectral_rad_incoming_agenda,
                                                const Agenda&                      spectral_rad_closed_surf_agenda,
                                                const Numeric&                     angle_cut,
                                                const Index&                       refinement,
                                                const Index&                       include_emission) try {
  ARTS_TIME_REPORT

  if (surf_field.bad_ellipsoid())
    arts::user_error("Surface field not properly set up - bad reference ellipsoid: {:B,}", surf_field.ellipsoid);

  const Size nf = freq_grid.size();
  const Size nq = jac_targets.x_size();

  require_surface_scattering_init(spectral_rad, spectral_rad_jac, nf, nq);

  const SurfacePoint surf_point = surf_field.at(ray_point.pos[1], ray_point.pos[2]);

  // Single outgoing (ray) direction; the incoming directions are the sun beams
  const Vector za_out{ray_point.los[0]};
  const Vector aa_out{ray_point.los[1]};

  // A beam is visible only above the horizon defined by the actual surface
  // normal; below it the direct term is hard-zero (no error), emission remains.
  // The surface normal is stored with the outward direction at za = 180, so its
  // ECEF image points inward; a beam is visible when it opposes that inward
  // vector.  The returned cosine is the projected-area factor cos(theta_inc)
  // between the beam line-of-sight and the actual surface normal; it weights
  // the scattered term because the diffuse BRDF is a dimensionless scattering
  // kernel (see LambertianSurfaceScatterer) and the beam deposits irradiance
  // proportional to that cosine.
  const auto [__, ecef_normal] = geodetic_los2ecef(ray_point.pos, surf_point.normal, surf_field.ellipsoid);
  const auto incidence_cos     = [&](const Vector2& los) {
    const auto [_, ecef_los_in] = geodetic_los2ecef(ray_point.pos, los, surf_field.ellipsoid);
    return -dot(ecef_los_in, ecef_normal);
  };

  const SurfaceParameters surface(
      jac_targets, surf_field, surf_spectral_field, freq_grid, ray_point.latitude(), ray_point.longitude());

  // One delta-function beam per sun, contributions summed; no suns means no
  // scattered term at all
  for (const auto& sun : suns) {
    // Gate on the geometric LOS first to avoid the search for invisible suns
    Vector2 los = sun_geometric_los(sun, ray_point.pos, surf_field);
    if (incidence_cos(los) <= 0.0) continue;

    // Refraction-aware beam direction via the observer agenda
    los = sun_refractive_los(ws, sun, ray_point.pos, surf_field, ray_path_obs_agenda, angle_cut, refinement);
    const Numeric cos_inc = incidence_cos(los);
    if (cos_inc <= 0.0) continue;

    const Vector za_in{los[0]};
    const Vector aa_in{los[1]};

    const SurfaceProperties sun_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                            surf_spectral_field,
                                                                                            ray_point.latitude(),
                                                                                            ray_point.longitude(),
                                                                                            ray_point.nreal,
                                                                                            freq_grid,
                                                                                            za_in,
                                                                                            aa_in,
                                                                                            za_out,
                                                                                            aa_out,
                                                                                            surface.parameters);

    // get the incoming radiation from this single beam direction
    StokvecVector spectral_rad_incoming;
    StokvecMatrix spectral_rad_incoming_jac;
    spectral_rad_incoming_agendaExecute(ws,
                                        spectral_rad_incoming,
                                        spectral_rad_incoming_jac,
                                        freq_grid,
                                        jac_targets,
                                        ray_point.pos,
                                        los,
                                        atm_field,
                                        surf_field,
                                        subsurf_field,
                                        spectral_rad_incoming_agenda);

    // No quadrature weights: the beam radiance is delta-weighted, but the
    // projected-area factor cos(theta_inc) at the actual surface normal still
    // applies
    add_surface_radiation(
        spectral_rad,
        spectral_rad_jac,
        surface,
        sun_props,
        [](const SurfaceProperties& x) { return at_directions(x.brdf_matrix_diffuse); },
        spectral_rad_incoming,
        spectral_rad_incoming_jac,
        cos_inc);
  }

  // Sub-surface emission with the diffuse emissivity.  The whole term is
  // skipped when include_emission is 0: a chain that also runs
  // spectral_radSurfaceScatteringDiffuse already adds it exactly once there,
  // and adding it here as well would double count it.
  if (include_emission) {
    // The diffuse emissivity depends only on the outgoing direction, so it is
    // evaluated once here with a dummy incidence for the emission term
    const SurfaceProperties emission_props = surf_models.get_surface_scattering_model_properties(surf_point,
                                                                                                 surf_spectral_field,
                                                                                                 ray_point.latitude(),
                                                                                                 ray_point.longitude(),
                                                                                                 ray_point.nreal,
                                                                                                 freq_grid,
                                                                                                 Vector{0.0},
                                                                                                 Vector{0.0},
                                                                                                 za_out,
                                                                                                 aa_out,
                                                                                                 surface.parameters);

    // get the subsurface emission
    StokvecVector spectral_rad_surface;
    StokvecMatrix spectral_rad_jac_surface;
    spectral_rad_surf_agendaExecute(ws,
                                    spectral_rad_surface,
                                    spectral_rad_jac_surface,
                                    freq_grid,
                                    jac_targets,
                                    ray_point,
                                    surf_field,
                                    subsurf_field,
                                    spectral_rad_closed_surf_agenda);

    add_surface_radiation(
        spectral_rad,
        spectral_rad_jac,
        surface,
        emission_props,
        [](const SurfaceProperties& x) { return at_directions(x.emissivity_vector_diffuse); },
        spectral_rad_surface,
        spectral_rad_jac_surface);
  }
}
ARTS_METHOD_ERROR_CATCH
