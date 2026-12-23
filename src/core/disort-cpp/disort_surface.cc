#include "disort_surface.h"

#include <arts_constants.h>
#include <debug.h>
#include <legendre.h>

#include <algorithm>
#include <cmath>

namespace disort {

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
  azimuth *= Constant::pi;

  // From the downward streams and, last, from the beam
  Vector mu(n_in + (beam ? 1 : 0), mu0);
  mu[Range(0, n_in)] = mu_in;

  const auto  reflection = surface.reflection(freq, mu, azimuth);
  const auto& rho        = reflection.diffuse;

  Matrix cosine(out.modes(), n_azimuth);
  for (Index m = 0; m < out.modes(); m++)
    for (Index k = 0; k < n_azimuth; k++) cosine[m, k] = std::cos(static_cast<Numeric>(m) * azimuth[k]);

  // The constant part of the reflection is in mode 0 only.  Taking it out of the sum keeps the albedo of a perfect
  // Lambertian reflector from rounding to above 1, which cdisort refuses.
  const auto mode = [&](const Index m, const Index i, const Index j) {
    const Numeric constant = rho[i, j, 0][0, 0];
    Numeric       sum      = 0.0;
    for (Index k = 0; k < n_azimuth; k++) sum += weights[k] * (rho[i, j, k][0, 0] - constant) * cosine[m, k];
    return Constant::pi * (m == 0 ? constant + sum : 2.0 * sum);
  };
  for (Index m = 0; m < out.modes(); m++) {
    for (Index i = 0; i < out.directions(); i++) {
      for (Index j = 0; j < n_in; j++) out.brdf()[m, i, j] = mode(m, i, j);
      if (beam) out.beam_brdf()[m, i] = mode(m, i, n_in);
    }
  }

  if (surface.specular())
    stdr::transform(reflection.specular, out.specular().begin(), [](const Muelmat& R) { return R[0, 0]; });

  return out;
}

}  // namespace disort
