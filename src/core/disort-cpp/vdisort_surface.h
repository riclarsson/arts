#pragma once

#include <horizontal_surface.h>

#include "vdisort.h"

namespace vdisort {

/** The reflection of surface models in VDISORT's combined Fourier representation
 *
 *  The modes of the diffuse part are those of the polarized reflection per
 *  steradian, in the azimuth of the reflected less that of the incoming
 *  propagation, by Gauss-Legendre quadrature over the full circle.  A
 *  Lambertian surface of albedo A has 2 A / pi from I to I in the cosine
 *  system of mode 0.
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

}  // namespace vdisort
