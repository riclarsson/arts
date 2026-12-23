#pragma once

#include <horizontal_surface.h>

#include "disort.h"

namespace disort {

/** The reflection of surface models in DISORT's Fourier convention
 *
 *  DISORT has only the intensity.  The modes of the diffuse part are
 *
 *    R_m = (2 - delta_m0) integral_0^pi rho(phi) cos(m phi) dphi
 *
 *  of the reflection rho of intensity to intensity per steradian, so that a
 *  Lambertian surface of albedo A has R_0 = A.  The integral is by
 *  Gauss-Legendre quadrature.
 *
 *  @param surface         The surface, for the upward directions to reflect into: the solver's upward streams, or
 *                         user directions
 *  @param freq            The frequency [Hz]
 *  @param number_of_modes The number of Fourier modes of the diffuse part.  A surface without one has no modes.
 *  @param mu_in           The cosines of the solver's downward streams, as positive numbers
 *  @param mu0             The cosine of the direct beam, or NaN without a beam.  A specular part refuses a beam.
 *  @param azimuth_quadrature_points The number of azimuths of the quadrature, if the reflection depends on azimuth
 */
[[nodiscard]] surface_reflection fourier_reflection(const surface_scattering::HorizontalSurface& surface,
                                                    Numeric                                      freq,
                                                    Index                                        number_of_modes,
                                                    const ConstVectorView&                       mu_in,
                                                    Numeric                                      mu0,
                                                    Index azimuth_quadrature_points = 100);

}  // namespace disort
