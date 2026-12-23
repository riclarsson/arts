#include "vdisort_surface.h"

#include <arts_constants.h>
#include <debug.h>
#include <legendre.h>

#include <cmath>
#include <utility>

namespace vdisort {
namespace {
//! The combined matrices of a mode from its ordinary cosine and sine coefficients
void fill_combined(rtepack::muelmat&       cosine,
                   rtepack::muelmat&       sine,
                   const rtepack::muelmat& ordinary_cosine,
                   const rtepack::muelmat& ordinary_sine,
                   const Index             mode) {
  cosine = rtepack::muelmat{0.0};
  sine   = rtepack::muelmat{0.0};
  if (mode == 0) {
    for (Index i = 0; i < 2; ++i)
      for (Index j = 0; j < 2; ++j) cosine[i, j] = ordinary_cosine[i, j];
    for (Index i = 2; i < 4; ++i)
      for (Index j = 2; j < 4; ++j) sine[i, j] = ordinary_cosine[i, j];
    return;
  }
  for (Index i = 0; i < 4; ++i)
    for (Index j = 0; j < 4; ++j) {
      const bool same_block = (i < 2) == (j < 2);
      if (same_block) {
        cosine[i, j] = ordinary_cosine[i, j];
        sine[i, j]   = ordinary_cosine[i, j];
      } else if (i < 2) {
        cosine[i, j] = -ordinary_sine[i, j];
        sine[i, j]   = ordinary_sine[i, j];
      } else {
        cosine[i, j] = ordinary_sine[i, j];
        sine[i, j]   = -ordinary_sine[i, j];
      }
    }
}

//! The same from the beam, which has only cosine azimuth terms
void fill_combined_beam(rtepack::muelmat&       cosine,
                        rtepack::muelmat&       sine,
                        const rtepack::muelmat& ordinary_cosine,
                        const rtepack::muelmat& ordinary_sine) {
  for (Index row = 0; row < 4; ++row)
    for (Index column = 0; column < 4; ++column) {
      cosine[row, column] = row < 2 ? ordinary_cosine[row, column] : ordinary_sine[row, column];
      sine[row, column]   = row < 2 ? ordinary_sine[row, column] : ordinary_cosine[row, column];
    }
}
}  // namespace

surface_reflection fourier_reflection(const surface_scattering::HorizontalSurface& surface,
                                      const Numeric                                freq,
                                      const Index                                  number_of_modes,
                                      const ConstVectorView&                       mu_in,
                                      const Numeric                                mu0,
                                      const Index                                  azimuth_quadrature_points) {
  if (number_of_modes < 0 or azimuth_quadrature_points <= 0)
    arts::user_error(
        "The Fourier modes of a surface must be a non-negative number, from a positive number of azimuths, but they "
        "are {} and {}.",
        number_of_modes,
        azimuth_quadrature_points);

  const bool  beam = not std::isnan(mu0);
  const Index n_in = mu_in.size();

  // One azimuth is as good as any for a reflection that is the same at all
  const Index n_azimuth = surface.dependence().azimuth ? azimuth_quadrature_points : 1;

  surface_reflection out(surface.diffuse() ? number_of_modes : 0, surface.directions(), n_in, mu0, surface.specular());

  Vector nodes(n_azimuth), weights(n_azimuth);
  Legendre::PositiveDoubleGaussLegendre(nodes, weights);

  Vector azimuth{nodes};
  azimuth *= Constant::two_pi;

  // From the downward streams and, last, from the beam
  Vector mu(n_in + (beam ? 1 : 0), mu0);
  mu[Range(0, n_in)] = mu_in;

  const auto  reflection = surface.reflection(freq, mu, azimuth);
  const auto& rho        = reflection.diffuse;

  Matrix cosine(out.modes(), n_azimuth), sine(out.modes(), n_azimuth);
  for (Index m = 0; m < out.modes(); m++)
    for (Index k = 0; k < n_azimuth; k++) {
      cosine[m, k] = std::cos(static_cast<Numeric>(m) * azimuth[k]);
      sine[m, k]   = std::sin(static_cast<Numeric>(m) * azimuth[k]);
    }

  // The ordinary cosine and sine coefficients (1 / 2 pi) int R cos(m phi) dphi of mode m, by the rule on [0, 2 pi],
  // with the factor 2 (2 - delta_m0); the sine one also with sine_sign.  The constant part of R is in the cosine
  // coefficient of mode 0 only, and is taken out of the sums.
  const auto ordinary = [&](const Index i, const Index j, const Index m, const Numeric sine_sign) {
    std::pair<rtepack::muelmat, rtepack::muelmat> cs{rtepack::muelmat{0.0}, rtepack::muelmat{0.0}};
    const rtepack::muelmat                        constant = rho[i, j, 0];
    for (Index k = 0; k < n_azimuth; k++) {
      const rtepack::muelmat varying  = rho[i, j, k] - constant;
      cs.first                       += weights[k] * cosine[m, k] * varying;
      cs.second                      += weights[k] * sine[m, k] * varying;
    }
    if (m == 0) cs.first += constant;
    const Numeric factor  = 2.0 * (m == 0 ? 1.0 : 2.0);
    cs.first             *= factor;
    cs.second            *= sine_sign * factor;
    return cs;
  };

  for (Index m = 0; m < out.modes(); m++) {
    for (Index i = 0; i < out.directions(); i++) {
      for (Index j = 0; j < n_in; j++) {
        const auto [c, s] = ordinary(i, j, m, 1.0);
        fill_combined(out.brdf()[cosine_mode, m, i, j], out.brdf()[sine_mode, m, i, j], c, s, m);
      }

      // VDISORT reconstructs the modes of the beam with phi_in - phi_out, and the reflection is by phi_out - phi_in
      if (beam) {
        const auto [c, s] = ordinary(i, n_in, m, -1.0);
        fill_combined_beam(out.beam_brdf()[cosine_mode, m, i], out.beam_brdf()[sine_mode, m, i], c, s);
      }
    }
  }

  if (surface.specular()) out.specular() = reflection.specular;

  return out;
}

}  // namespace vdisort
