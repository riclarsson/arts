.. _Sec Surface scattering concept:

Surface scattering framework
############################

This page develops the mathematics and physics of the ARTS surface scattering
framework, the BRDF-based lower boundary condition of the radiative transfer
equation.  The user interface is described in :doc:`user.surface_scattering`,
the implementation in :doc:`dev.surface_scattering`.

The boundary condition
**********************

When a ray path terminates at the surface, the upwelling spectral radiance is
the sum of the incoming radiance scattered by the surface and the surface or
sub-surface emission attenuated by the surface's own transparency:

.. math::

  \mathbf{I}_\text{out}(\nu, \Omega_\text{out})
    = \sum_{\Omega_\text{in}}
        \mathbf{BRDF}(\nu, \Omega_\text{in}, \Omega_\text{out})
        \mathbf{I}_\text{in}(\nu, \Omega_\text{in})
    + \boldsymbol{\varepsilon}(\nu, \Omega_\text{out})
      \mathbf{I}_\text{surface}(\nu, \Omega_\text{out})

All quantities are fully polarimetric: :math:`\mathbf{I}` are Stokes vectors,
while the BRDF and the emissivity :math:`\boldsymbol{\varepsilon}` are 4×4
Mueller tensors.  Angles of incidence are measured from the *actual* local
surface normal supplied by the surface field.

The sum over :math:`\Omega_\text{in}` is a discretised integral over the
incoming hemisphere; how it is sampled is a design choice of the framework and
is discussed in `Sampling of the incoming radiation`_ below.

Model families and Kirchhoff consistency
****************************************

A surface scattering model provides a BRDF and, complementarily, an emissivity.
Every built-in model ships the *complementary* emissivity built in, so
Kirchhoff's law is enforced at the model level, not by the radiative transfer
machinery: unpolarized radiation :math:`\mathbf{e}_I = [1,0,0,0]^\top` that is the
same from all directions leaves the surface unchanged,

.. math::

  \left(\mathbf{BRDF} + \boldsymbol{\varepsilon}\right)\mathbf{e}_I = \mathbf{e}_I .

The specular models have :math:`\mathbf{BRDF} + \boldsymbol{\varepsilon} =
\mathbf{I}_4`.

The matrices of the specular models below are those in the plane of incidence,
which holds the ray and the surface normal.  Where the ground slopes across the
ray, this plane is not vertical, and the matrices are turned to the polarization
bases of the incoming and the outgoing ray as described in
:ref:`Sec Polarization reflection`.  The emissivity is the complement of the
turned matrix, so such ground also emits :math:`U`.

The models are:

Lambertian (diffuse)
  Isotropic scattering with spectrally varying reflectivity :math:`r(\nu)`:

  .. math::

    \mathbf{BRDF}_\text{diffuse} = \mathrm{diag}(r, 0, 0, 0),
    \qquad
    \boldsymbol{\varepsilon}_\text{diffuse} = \mathrm{diag}(1-r, 0, 0, 0)

  Only the intensity is scattered and emitted: the surface depolarizes what it
  reflects.

Hapke, RPV and Ross-Li (diffuse)
  Land surfaces, of which only the intensity is scattered:
  :math:`\mathbf{BRDF}_\text{diffuse} = \pi\,\mathrm{diag}(\rho, 0, 0, 0)` with
  the BRDF :math:`\rho` per steradian in `Reflection by land`_.

Cox-Munk (diffuse)
  The rough sea, which polarizes what it reflects:
  :math:`\mathbf{BRDF}_\text{diffuse} = \pi\,\boldsymbol\rho` with the BRDF matrix
  :math:`\boldsymbol\rho` per steradian in `Reflection by the rough sea`_.

Fresnel (specular)
  Specular reflection from a medium of refractive index :math:`n_2(\nu)`, which
  is complex if the medium absorbs,
  under an incident medium of index :math:`n_1`, computed from the Fresnel
  amplitude reflectances :math:`R_v, R_h` at the incidence angle:

  .. math::

    \mathbf{BRDF}_\text{specular} = \mathbf{M}(R_v, R_h),
    \qquad
    \boldsymbol{\varepsilon}_\text{specular} = \mathbf{I}_4 - \mathbf{M}(R_v, R_h)

  This is the polarimetric Fresnel reflectance Mueller matrix (the same tensor
  as in :meth:`~pyarts3.workspace.Workspace.spectral_surf_reflFlatRealFresnel`).

Flat scalar (specular)
  Angle-independent power reflectance :math:`R(\nu) \in [0, 1]`, the same for
  vertical and horizontal polarization:

  .. math::

    \mathbf{BRDF}_\text{specular} = R\,\mathrm{diag}(1, 1, -1, -1),
    \qquad
    \boldsymbol{\varepsilon}_\text{specular} = \mathbf{I}_4 - \mathbf{BRDF}_\text{specular}

  This is an isotropic mirror, see
  :ref:`Sec Polarization reflectance without phase` (the same matrix as in
  :meth:`~pyarts3.workspace.Workspace.spectral_surf_reflFlatScalar`).

Empirical (specular)
  TESSEM for the ocean and TELSEM for land give the emissivities :math:`e_v` and
  :math:`e_h` at the incidence angle.  The surface is a mirror of the power
  reflectances :math:`1-e_v` and :math:`1-e_h`, with the matrix of
  :ref:`Sec Polarization reflectance without phase`:

  .. math::

    \mathbf{BRDF}_\text{specular} = \mathbf{M}(1-e_v, 1-e_h),
    \qquad
    \boldsymbol{\varepsilon}_\text{specular} = \mathbf{I}_4 - \mathbf{BRDF}_\text{specular}

  These are the matrices of
  :meth:`~pyarts3.workspace.Workspace.spectral_surf_reflTessem` and
  :meth:`~pyarts3.workspace.Workspace.spectral_surf_reflTelsem`.

Each model fills only the tensor pair of its own family — a diffuse model
leaves the specular pair empty and vice versa — so a Lambertian and a specular
model can be blended at the same point without interference: their
contributions simply add in different tensor channels.

The emissivity of the land surfaces and of the rough sea is what they do not
reflect of isotropic radiation,

.. math::

  \boldsymbol{\varepsilon}_\text{diffuse}(\Omega_\text{out})
    = \mathbf{I}_4 - \int \boldsymbol\rho(\Omega_\text{in}, \Omega_\text{out})
      \cos\theta_\text{in}\,\mathrm{d}\Omega_\text{in},

where the land surfaces have only the element of the intensity.

Reflection by land
******************

The BRDFs of land surfaces are functions of the cosines :math:`\mu` and
:math:`\mu'` of the angles between the surface normal and the reflected and the
incoming ray, and of the azimuth :math:`\phi` between the propagation of the two.
All have a peak in the direction back to the source, the hot spot, where the
surface hides its own shadows.  There, the phase angle :math:`\alpha` between the
two rays is zero:

.. math::

  \cos\alpha = \mu\mu' - \sqrt{1-\mu^2}\sqrt{1-\mu'^2}\cos\phi .

Hapke
  A soil of particles with the single-scattering albedo :math:`w` and an
  opposition effect of the amplitude :math:`B_0` and the width :math:`h`:

  .. math::

    \rho = \frac{w}{4\pi(\mu+\mu')}
      \left[\left(1 + \frac{B_0 h}{h+\tan(\alpha/2)}\right)
      \left(1+\tfrac12\cos\alpha\right) + H(\mu)H(\mu') - 1\right],
    \qquad
    H(\mu) = \frac{1+2\mu}{1+2\mu\sqrt{1-w}} .

Rahman-Pinty-Verstraete (RPV)
  An empirical form for soil and vegetation, of the amplitude :math:`\rho_0`, the
  exponent :math:`k`, the asymmetry :math:`g` and the hot spot :math:`h`:

  .. math::

    \rho = \rho_0 \left[\mu\mu'(\mu+\mu')\right]^{k-1}
      \frac{1-g^2}{\left(1+g^2+2g\cos\alpha\right)^{3/2}}
      \left(1 + \frac{1-h}{1+G}\right),
    \qquad
    G^2 = \tan^2\theta + \tan^2\theta' + 2\tan\theta\tan\theta'\cos\phi .

Ross-Li
  Vegetation as the weighted sum of isotropic reflection and two kernels:

  .. math::

    \rho = f_\text{iso} + f_\text{vol} K_\text{vol} + f_\text{geo} K_\text{geo} .

  The volumetric (Ross-Thick) kernel is that of a dense canopy of leaves, with a
  hot spot of the angular width :math:`\alpha_0`:

  .. math::

    K_\text{vol} = \frac{4}{3\pi}
      \frac{\left(\tfrac\pi2-\alpha\right)\cos\alpha+\sin\alpha}{\mu+\mu'}
      \left(1+\frac{1}{1+\alpha/\alpha_0}\right) - \frac13 .

  The geometric (reciprocal Li-Sparse) kernel :math:`K_\text{geo}` is that of the
  shadows of sparse crowns on the ground.  The sum is zero where it would be
  negative.

These are the forms used by DISORT 4.

Reflection by the rough sea
***************************

The model of Cox and Munk is a sea of flat facets, each of which is a mirror.
The facet that mirrors the incoming ray into the outgoing one has its normal
along the bisector of the two directions, at the angle :math:`\theta_n` to the
vertical.  The wind sets how many facets have this slope:

.. math::

  \boldsymbol\rho = \frac{S}{4\mu\mu'\cos^4\theta_n}
    \frac{\exp\left(-\tan^2\theta_n/\sigma^2\right)}{\pi\sigma^2}
    \,\mathbf{M}(R_v, R_h),
  \qquad
  \sigma^2 = 0.003 + 0.00512\,v,

with the wind speed :math:`v` in m/s.  :math:`\mathbf{M}` is the Fresnel
reflectance of the facet at its own incidence angle.  The plane of incidence of a
facet is not vertical, so the matrix is turned to the polarization bases of the
two rays (see :ref:`Sec Polarization reflection`), and unpolarized light gets both
:math:`Q` and :math:`U`.

The factor :math:`S \le 1` is the part of the facets that no other facet shadows.
It matters where one of the rays is close to the horizon.  Without shadowing,
:math:`S = 1`.

The refractive index may be complex.  Its imaginary part describes the absorption
by the water, which changes the phase between the two polarizations and couples
:math:`U` and :math:`V`.

Units convention
****************

The stored BRDFs are *dimensionless scattering kernels*, not physical BRDFs
in :math:`[\mathrm{sr}^{-1}]`, which they are :math:`\pi` times: the physical
Lambertian BRDF would be :math:`r/\pi`, but ARTS stores just :math:`r`.  Consistently, the angular
quadrature weights are *raw multipliers* — the scattering methods insert no
geometric factors themselves.  For physical flux conservation the weights must
therefore carry the projected solid angle factor :math:`\cos(\theta_\text{in})
\,\mathrm{d}\Omega`; with plain solid-angle weights :math:`\sin(\theta)\,
\mathrm{d}\theta\,\mathrm{d}\phi` a uniform incoming radiance field would
reflect with effective reflectance :math:`2\pi r` instead of :math:`r`.

The two exceptions are built in: the sun-beam diffuse method folds the
projected-area factor :math:`\cos(\theta_\text{inc})` in itself (a single sun
beam scatters as :math:`r \cos(\theta_\text{inc}) \mathbf{I}_\text{beam}`),
and the sun-beam specular method needs no weight at all because specular
reflection conserves radiance along the mirror direction.

Sampling of the incoming radiation
**********************************

The four scattering methods of the framework differ in *which* tensor pair they
contract and *how* they sample the incoming direction integral:

.. list-table::
   :header-rows: 1

   * - 
     - Diffuse tensors
     - Specular tensors
   * - **Hemispheric sampling**
     - Quadrature over a user grid :math:`\theta \times \phi`
     - Single mirror direction of the outgoing ray
   * - **Sun beams**
     - One delta beam per sun, with :math:`\cos\theta_\text{inc}` folded in
     - Contributes only if the mirror direction hits the solar disc

Two geometric facts govern all four:

*Horizon gating.*  Incoming directions are checked against the horizon defined
by the *actual* surface normal.  Directions below that horizon contribute
nothing; directions that a flat horizon would hide but the tilt exposes *are*
included.  For the quadrature this means the zenith grid must extend beyond
90° to capture directions made visible by a surface tilt.

*The solar disc.*  The sun is an extended source of angular radius
:math:`\alpha = \arcsin(R_\text{sun}/d_\text{sun}) \approx 0.27°`.  A practical
quadrature cannot resolve it, so suns enter exactly only through the sun-beam
methods, which test whether the relevant direction falls inside the disc —
first geometrically, then on the refraction-aware beam line-of-sight obtained
from the observer path agenda.  The same disc test gates the local horizon for
beams: a sun below the tilted horizon contributes nothing.

Additive structure and double counting
**************************************

The scattering methods are *additive*: each adds its contribution to
``spectral_rad`` and ``spectral_rad_jac``, after an initialisation method sizes
and zeroes them.  This makes the boundary condition composable — any subset of
the four methods can be chained in any order behind one initialisation.

The price of composition is two bookkeeping obligations, because the emission
term and the sun are reachable by more than one method:

*Emission.*  Each method adds its tensor family's emission term.  Pairing a
hemispheric method with its sun-beam counterpart must therefore disable the
emission of the sun-beam method, or the emission is counted twice.

*The sun.*  With suns present, the quadrature or mirror direction may also
contain the solar disc.  When a sun-beam method is chained, the hemispheric
methods must *exclude* directions containing a sun, or the sun is counted
twice.  Without a sun-beam method in the chain, the exclusion must stay off —
the hemispheric route is then the only route to the sun.

With both obligations honoured, the chain satisfies the exact identity

.. math::

  \mathbf{I}_\text{full}
    = \mathbf{I}_\text{hemispheric}
    + \mathbf{I}_\text{sun-beams}
    - \boldsymbol{\varepsilon}\,\mathbf{I}_\text{surface}

to machine precision, whenever no traced direction already contains a sun.

Jacobian propagation
********************

The Jacobian of the outgoing radiance has a part from the incoming radiance and
the surface emission, and a part from the surface itself:

.. math::

  \frac{\partial \mathbf{I}_\text{out}}{\partial x}
    = \sum_{\Omega_\text{in}} \left( \mathbf{BRDF}\,
        \frac{\partial \mathbf{I}_\text{in}}{\partial x}
      + \frac{\partial \mathbf{BRDF}}{\partial x}\, \mathbf{I}_\text{in} \right)
    + \boldsymbol{\varepsilon}\,
      \frac{\partial \mathbf{I}_\text{surface}}{\partial x}
    + \frac{\partial \boldsymbol{\varepsilon}}{\partial x}\,
      \mathbf{I}_\text{surface}

The agenda of the incoming radiance gives
:math:`\partial \mathbf{I}_\text{in} / \partial x`, for the atmospheric state and
anything else along the incoming paths.  The agenda of the surface emission gives
:math:`\partial \mathbf{I}_\text{surface} / \partial x`, for the surface
temperature and the properties of the subsurface.

The surface models give the derivatives of their tensors by the surface
properties that they read, such as a reflectivity, a refractive index, or the
wind speed.  The two derivatives of one model are not independent: a surface that
reflects more emits less.  A property can therefore be retrieved only where the
incoming radiance differs from the surface emission.

With averaged models, the weight of model :math:`i` is
:math:`w_i = m_i / \sum_k m_k` for the masks :math:`m`, and the tensors change
with the masks as

.. math::

  \frac{\partial}{\partial m_j} \sum_i w_i \mathbf{BRDF}_i
    = \frac{1}{\sum_k m_k} \left( \mathbf{BRDF}_j
      - \sum_i w_i \mathbf{BRDF}_i \right)

and the same for the emissivity.  If the model with the largest mask is used
alone, small changes of the masks change nothing and the derivatives are zero.

.. note::

   The normal of the surface follows from its elevation.  The change of the
   reflection with the normal is not part of the Jacobian.
