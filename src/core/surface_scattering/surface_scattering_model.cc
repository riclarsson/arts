#include "surface_scattering_model.h"

#include <compare.h>
#include <xml_io_base.h>
#include <xml_io_stream_core.h>
#include <xml_io_stream_variant.h>

#include <algorithm>
#include <iostream>
#include <numeric>

#include "rtepack.h"

void MapOfSurfaceScatteringModel::add(const std::string&                                name,
                                      const surface_scattering::SurfaceScatteringModel& model) {
  models[name] = model;
}

Vector MapOfSurfaceScatteringModel::get_raw_weighting(const SurfacePoint& surf_point) const {
  const Index N_models = models.size();
  Vector      weights(N_models, 0.);
  //loop over MapOfSurfaceScatteringModel
  Index i = 0;
  for (const auto& [key, model] : models) {
    //now we have to check if in Surface point is a variable with the same name
    // as the key in the map
    if (surf_point.contains(SurfacePropertyTag{key})) {
      //if it is we have to get the value of this variable and compare it with the current maximum
      weights[i] = surf_point[SurfacePropertyTag{key}];
    } else {
      weights[i] = 0.;
    }
    i++;
  }

  // Negative masks make the weighting schemes meaningless (Average would
  // normalize by a possibly non-positive sum, Maximum could pick a negative
  // mask as the winner)
  i = 0;
  for (const auto& [key, model] : models) {
    if (weights[i] < 0.0)
      arts::user_error(
          "Surface mask {} is negative ({}) at this point — "
          "surface masks must be non-negative.",
          key,
          weights[i]);
    ++i;
  }

  return weights;
}

Vector MapOfSurfaceScatteringModel::maximum_weighting(const SurfacePoint& surf_point) const {
  Vector weights = get_raw_weighting(surf_point);
  // Winner takes all: every weight below the maximum mask value becomes 0,
  // the maximum one(s) become 1
  Numeric max_weight = *std::max_element(weights.begin(), weights.end());
  for (auto& w : weights) {
    if (w < max_weight) {
      w = 0.;
    } else {
      w = 1.;
    }
  }

  // More than one model shares the maximum mask value -> split the weight
  // equally; all-zero masks leave every model at 1/N
  Numeric sum_weights = std::accumulate(weights.begin(), weights.end(), 0.);
  if (sum_weights > 1) {
    for (auto& w : weights) { w /= sum_weights; }
  }

  return weights;
}

Vector MapOfSurfaceScatteringModel::average_weighting(const SurfacePoint& surf_point) const {
  Vector weights = get_raw_weighting(surf_point);
  // Mask-weighted average: normalize the raw masks to sum 1; an all-zero
  // mask leaves all weights at 0 (no scattering at this point)
  Numeric sum_weights = std::accumulate(weights.begin(), weights.end(), 0.);

  if (sum_weights > 0) {
    for (auto& w : weights) { w /= sum_weights; }
  }

  return weights;
}

Matrix MapOfSurfaceScatteringModel::weighting_derivatives(
    const Vector&                                            weights,
    const SurfacePoint&                                      surf_point,
    const std::vector<surface_scattering::SurfaceParameter>& parameters) const {
  Matrix out(parameters.size(), weights.size(), 0.0);

  // The winner of Maximum does not depend on by how much it wins
  if (weighting_option != Weighting::Average) return out;

  const Vector  masks = get_raw_weighting(surf_point);
  const Numeric total = std::accumulate(masks.begin(), masks.end(), 0.0);
  if (not(total > 0.0)) return out;

  // The weights are masks / total
  for (Size i = 0; i < parameters.size(); i++) {
    for (Size mask = 0; const auto& key : models | stdv::keys) {
      if (parameters[i].key == surface_scattering::SurfaceParameterKey{SurfaceKeyVal{SurfacePropertyTag{key}}}) {
        for (Size j = 0; j < weights.size(); j++) out[i, j] = ((j == mask ? 1.0 : 0.0) - weights[j]) / total;
      }
      mask++;
    }
  }

  return out;
}

Vector MapOfSurfaceScatteringModel::weighting(const SurfacePoint& surf_point) const {
  switch (weighting_option) {
    case Weighting::Maximum: return maximum_weighting(surf_point);
    case Weighting::Average: return average_weighting(surf_point);
  }
  arts::user_error("Invalid weighting option");
}

std::set<String> MapOfSurfaceScatteringModel::parameters() const {
  std::set<String> out;
  for (const auto& model : models | stdv::values)
    out.insert_range(std::visit([](const auto& m) { return m.parameters(); }, model));
  return out;
}

surface_scattering::SurfaceDependence MapOfSurfaceScatteringModel::dependence(
    const SurfacePoint& surf_point, const SurfaceSpectralField& surf_spectral_field) const {
  surface_scattering::SurfaceDependence out;
  if (models.empty()) return out;

  const Vector weights = weighting(surf_point);
  for (Index i = 0; const auto& model : models | stdv::values) {
    if (weights[i++] == 0.0) continue;
    const auto x  = std::visit([&](const auto& m) { return m.dependence(surf_spectral_field); }, model);
    out.frequency = out.frequency or x.frequency;
    out.azimuth   = out.azimuth or x.azimuth;
  }
  return out;
}

surface_scattering::SurfaceScatteringModelProperties
MapOfSurfaceScatteringModel::get_surface_scattering_model_properties(
    const SurfacePoint&                                      surf_point,
    const SurfaceSpectralField&                              surf_spectral_field,
    Numeric                                                  lat,
    Numeric                                                  lon,
    Numeric                                                  n_above,
    const AscendingGrid&                                     f_grid,
    const Vector&                                            za_inc_grid,
    const Vector&                                            aa_inc_grid,
    const Vector&                                            za_scat_grid,
    const Vector&                                            aa_scat_grid,
    const std::vector<surface_scattering::SurfaceParameter>& derivatives) const {
  if (models.empty()) {
    // No models at all: every component is missing (consumers read that as zero)
    return surface_scattering::SurfaceScatteringModelProperties{};
  }

  const auto visitor = [&](const auto& model) -> surface_scattering::SurfaceScatteringModelProperties {
    static_assert(
        requires {
          model.get_surface_scattering_model_properties(surf_point,
                                                        surf_spectral_field,
                                                        lat,
                                                        lon,
                                                        n_above,
                                                        f_grid,
                                                        za_inc_grid,
                                                        aa_inc_grid,
                                                        za_scat_grid,
                                                        aa_scat_grid,
                                                        derivatives);
        },
        "Every surface scattering model variant member must implement "
        "get_surface_scattering_model_properties");

    return model.get_surface_scattering_model_properties(surf_point,
                                                         surf_spectral_field,
                                                         lat,
                                                         lon,
                                                         n_above,
                                                         f_grid,
                                                         za_inc_grid,
                                                         aa_inc_grid,
                                                         za_scat_grid,
                                                         aa_scat_grid,
                                                         derivatives);
  };

  const Vector weights = weighting(surf_point);

  //Now we have to sum if we have more than one model, but we have to weight the models according to the weights
  //A model without weight may not be defined here, such as one of land over the ocean, and is left out
  const Matrix dweights = weighting_derivatives(weights, surf_point, derivatives);
  const auto   is_used  = [&](const Index i) {
    return weights[i] != 0.0 or stdr::any_of(StridedConstVectorView{dweights[joker, i]}, Cmp::ne(0.0));
  };

  // For all the models at once, so that the error is complete
  std::vector<String> names;
  for (Index i = 0; const auto& model : models | stdv::values) {
    if (is_used(i++)) names.append_range(std::visit([](const auto& m) { return m.parameters(); }, model));
  }
  surface_scattering::check_parameters(names, surf_point, surf_spectral_field);

  surface_scattering::SurfaceScatteringModelProperties bsp;
  bsp.derivatives.resize(derivatives.size());
  for (Index i = 0; const auto& model : models | stdv::values) {
    const bool                   used    = is_used(i);
    const Numeric                weight  = weights[i];
    const StridedConstVectorView dweight = dweights[joker, i];
    i++;

    if (not used) continue;

    surface_scattering::SurfaceScatteringModelProperties model_props = std::visit(visitor, model);

    // The derivative of weight times properties, by the weight and by the properties
    const auto model_derivatives = std::exchange(model_props.derivatives, {});
    for (Size k = 0; k < derivatives.size(); k++) {
      const auto add = [&out = bsp.derivatives[k]](surface_scattering::SurfaceScatteringModelProperties x,
                                                   const Numeric                                        w) {
        if (w == 0.0) return;
        x   *= w;
        out += x;
      };
      add(model_props, dweight[k]);
      if (k < model_derivatives.size()) add(model_derivatives[k], weight);
    }

    if (weight == 0.0) continue;
    model_props *= weight;
    bsp         += model_props;
  }
  return bsp;
}

surface_scattering::SurfaceScatteringModelProperties& surface_scattering::SurfaceScatteringModelProperties::operator+=(
    const surface_scattering::SurfaceScatteringModelProperties& other) {
  // Null-aware accumulation: a missing component contributes nothing, and a
  // component that only one side has is adopted as-is
  const auto add = [](auto& self, const auto& rhs) {
    if (rhs) {
      if (self) {
        *self += *rhs;
      } else {
        self = rhs;
      }
    }
  };

  add(brdf_matrix_diffuse, other.brdf_matrix_diffuse);
  add(emissivity_vector_diffuse, other.emissivity_vector_diffuse);
  add(brdf_matrix_specular, other.brdf_matrix_specular);
  add(emissivity_vector_specular, other.emissivity_vector_specular);

  if (derivatives.size() < other.derivatives.size()) derivatives.resize(other.derivatives.size());
  for (Size k = 0; k < other.derivatives.size(); k++) derivatives[k] += other.derivatives[k];
  return *this;
}

surface_scattering::SurfaceScatteringModelProperties& surface_scattering::SurfaceScatteringModelProperties::operator*=(
    Numeric scalar) {
  if (brdf_matrix_diffuse) *brdf_matrix_diffuse *= scalar;
  if (emissivity_vector_diffuse) *emissivity_vector_diffuse *= scalar;
  if (brdf_matrix_specular) *brdf_matrix_specular *= scalar;
  if (emissivity_vector_specular) *emissivity_vector_specular *= scalar;
  for (auto& derivative : derivatives) derivative *= scalar;
  return *this;
}

void xml_io_stream<MapOfSurfaceScatteringModel>::write(std::ostream&                      os,
                                                       const MapOfSurfaceScatteringModel& x,
                                                       bofstream*                         pbofs,
                                                       std::string_view                   name) {
  XMLTag tag(type_name, "name", name, "nelem", x.models.size());
  tag.write_to_stream(os);

  for (const auto& [key, model] : x.models) {
    // Write the entry key as a String
    xml_write_to_stream(os, String{key}, pbofs);
    // Write the variant model
    xml_write_to_stream(os, model, pbofs);
  }

  tag.write_to_end_stream(os);
}

void xml_io_stream<MapOfSurfaceScatteringModel>::read(std::istream&                is,
                                                      MapOfSurfaceScatteringModel& x,
                                                      bifstream*                   pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  Size nelem = 0;
  tag.get_attribute_value("nelem", nelem);
  x.models.clear();

  for (Size i = 0; i < nelem; ++i) {
    String key;
    xml_read_from_stream(is, key, pbifs);
    surface_scattering::SurfaceScatteringModel model{surface_scattering::LambertianSurfaceScatterer{}};
    xml_read_from_stream(is, model, pbifs);
    x.models[key] = std::move(model);
  }

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
