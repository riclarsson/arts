.. _Sec Polarization geometry:

Polarization geometry
#####################

A Stokes vector describes a field relative to a pair of reference directions
across its ray.  This page defines the pair that ARTS uses, and how a Stokes
vector changes with the pair, by scattering and by reflection.  The Stokes
components are introduced in :ref:`the Stokes vector section <stok-vec>`.

.. _Sec Polarization basis:

The polarization basis of a ray
*******************************

.. plot:: Figs/concept/polarization_basis.py
   :show-source-link: no
   :alt: The basis of a ray that goes up and of one that goes down, and a change of basis

   The basis of a ray.  :math:`\hat v` lies in the vertical plane of the ray
   (blue) and :math:`\hat h` in the horizontal one (grey).  A change of basis
   turns both about :math:`\hat k`.

A ray is described by its propagation direction :math:`\hat k`, the direction
in which the radiation travels, also when a calculation follows it backwards
from a sensor.  With :math:`\hat z` the local up direction, its meridional
basis is

.. math::

   \hat h = \frac{\hat k\times\hat z}{|\hat k\times\hat z|},\qquad
   \hat v = \hat h\times\hat k .

:math:`\hat h` is horizontal, :math:`\hat v` points upwards, and
:math:`(\hat v,\hat h,\hat k)` is right-handed, both for rays that go up and
for rays that go down.  In the local east-north-up frame, a propagation
direction with zenith angle :math:`\theta` and azimuth :math:`\alpha`,
clockwise from north seen from above, has

.. math::

   \hat k = (\sin\theta\sin\alpha,\ \sin\theta\cos\alpha,\ \cos\theta),
   \qquad
   \hat h = (\cos\alpha,\ -\sin\alpha,\ 0).

For a ray along :math:`\pm\hat z`, this :math:`\hat h` still holds, so its basis
depends on the azimuth given to the ray.

With the field
:math:`\vec E(t) = \Re\left[(E_v\hat v + E_h\hat h)e^{-i\omega t}\right]`, the
Stokes vector in this basis is

.. math::

   I = |E_v|^2+|E_h|^2,\qquad
   Q = |E_v|^2-|E_h|^2,\qquad
   U = 2\,\Re\left(E_vE_h^*\right),\qquad
   V = 2\,\Im\left(E_vE_h^*\right).

.. plot:: Figs/concept/polarization_stokes.py
   :show-source-link: no
   :alt: The path of the electric field for positive and negative Q, U and V

   The path of the electric field in fully polarized radiation, seen along
   :math:`\hat k`.  Positive :math:`Q` is vertical and positive :math:`V` left
   circular polarization.

The polarized solvers (:doc:`concept.disort`, :doc:`concept.rt3`,
:doc:`concept.rt4`) and the scattering and reflection below use the same
definitions.

Changing the basis
******************

Two bases of the same ray differ by a rotation about :math:`\hat k` through the
angle :math:`\psi`, from :math:`\hat v` towards :math:`\hat h`,

.. math::

   \cos\psi = \hat v'\cdot\hat v,\qquad \sin\psi = \hat v'\cdot\hat h .

The Stokes vector in the new basis is :math:`\vec I' = \mathbf L(\psi)\vec I`,

.. math::

   \mathbf L(\psi) =
   \begin{bmatrix}
      1 & 0 & 0 & 0\\
      0 & \cos2\psi & \sin2\psi & 0\\
      0 & -\sin2\psi & \cos2\psi & 0\\
      0 & 0 & 0 & 1
   \end{bmatrix}.

A basis of the other handedness, such as :math:`(\hat v,-\hat h)`, is not
reached by a rotation.  It changes the signs of :math:`U` and :math:`V`, and
ARTS does not use it.

Near the zenith and the nadir the meridians converge, so the bases of two
nearly parallel rays can differ much: by the difference of their azimuths.

Jones and Mueller matrices
**************************

An interaction that does not depolarize maps the field components of the
incident ray to those of the outgoing ray, each in its own basis, by a complex
:math:`2\times2` Jones matrix,

.. math::

   \begin{bmatrix}E_v'\\E_h'\end{bmatrix}
   = \mathbf J\begin{bmatrix}E_v\\E_h\end{bmatrix}.

Its Mueller matrix, which maps the Stokes vectors, is

.. math::

   \mathbf M = \mathbf A\left(\mathbf J\otimes\mathbf J^*\right)\mathbf A^{-1},
   \qquad
   \mathbf A =
   \begin{bmatrix}
      1 & 0 & 0 & 1\\
      1 & 0 & 0 & -1\\
      0 & 1 & 1 & 0\\
      0 & -i & i & 0
   \end{bmatrix},

where :math:`\mathbf A` takes the products
:math:`(E_vE_v^*, E_vE_h^*, E_hE_v^*, E_hE_h^*)` to the Stokes vector.

.. _Sec Polarization scattering:

Scattering
**********

.. plot:: Figs/concept/polarization_scattering.py
   :show-source-link: no
   :alt: The scattering plane and the meridians of two rays on the sphere of directions

   The sphere of directions, seen from outside.  The scattering plane (blue)
   holds both rays, and the vertical plane of each is a meridian (dashed).

The scattering matrix :math:`\mathbf F(\Theta)` of randomly oriented particles
with a plane of symmetry is defined in the scattering plane, which holds the
incident and the outgoing ray :cite:p:`Mishchenko:02`.  With its normal

.. math::

   \hat N = \frac{\hat k_\mathrm{in}\times\hat k_\mathrm{out}}
                 {|\hat k_\mathrm{in}\times\hat k_\mathrm{out}|},

the scattering-plane basis of either ray is
:math:`(\hat N\times\hat k, \hat N)`, and

.. math::

   \mathbf F =
   \begin{bmatrix}
      F_{11} & F_{12} & 0 & 0\\
      F_{12} & F_{22} & 0 & 0\\
      0 & 0 & F_{33} & F_{34}\\
      0 & 0 & -F_{34} & F_{44}
   \end{bmatrix}.

The phase matrix between the meridional bases of the two rays is

.. math::

   \mathbf Z = \mathbf L(\psi_\mathrm{out})\,\mathbf F(\Theta)\,
               \mathbf L(\psi_\mathrm{in}),

where :math:`\psi_\mathrm{in}` turns the incident meridional basis into the
scattering-plane basis, and :math:`\psi_\mathrm{out}` turns the scattering-plane
basis into the outgoing meridional basis.

Exactly forward and backward, any plane through the ray is a scattering plane.
There :math:`F_{12}=F_{34}=0` and :math:`F_{22}=\pm F_{33}`, and
:math:`\mathbf Z` is the same for all of them.

Bohren and Huffman, and Mishchenko, define :math:`U` with the other sign.
Their matrices become those of ARTS as :math:`\mathbf D\mathbf M\mathbf D` with
:math:`\mathbf D=\mathrm{diag}(1,1,-1,1)`, which changes the sign of
:math:`F_{34}`, and of the :math:`U` row and column of a phase matrix.  For a
sphere with the amplitudes :math:`S_1` (perpendicular) and :math:`S_2`
(parallel) of Bohren and Huffman, :math:`\mathbf F` is the Mueller matrix of
:math:`\mathrm{diag}(S_2,S_1)`, with :math:`F_{34}=-\Im(S_2S_1^*)`, as in
:cite:t:`Evans1991`.

.. _Sec Polarization reflection:

Surface reflection
******************

.. plot:: Figs/concept/polarization_reflection.py
   :show-source-link: no
   :alt: The incident, reflected and refracted ray in the plane of incidence of a surface element

   Reflection by a surface element, in its plane of incidence.  :math:`\hat s`
   points out of the page.

A surface element reflects a ray into another when its normal :math:`\hat n`
bisects :math:`-\hat k_\mathrm{in}` and :math:`\hat k_\mathrm{out}`.  The element
is a flat surface, or a facet of a rough one.  The reflection is
described in the plane of incidence, with

.. math::

   \hat s = \frac{\hat k_\mathrm{in}\times\hat n}
                 {|\hat k_\mathrm{in}\times\hat n|},
   \qquad
   \hat p = \hat s\times\hat k,

where :math:`(\hat p,\hat s,\hat k)` is right-handed for both rays.  The two
components are reflected independently, :math:`E_p' = r_v E_p` and
:math:`E_s' = r_h E_s`, with the Fresnel amplitudes

.. math::

   r_v = \frac{n_2\cos\theta_1-n_1\cos\theta_2}{n_2\cos\theta_1+n_1\cos\theta_2},
   \qquad
   r_h = \frac{n_1\cos\theta_1-n_2\cos\theta_2}{n_1\cos\theta_1+n_2\cos\theta_2},

for the angle of incidence :math:`\theta_1` and the angle of refraction
:math:`\theta_2`.  Their Mueller matrix is

.. math::

   \mathbf R_F = \frac12
   \begin{bmatrix}
      |r_v|^2+|r_h|^2 & |r_v|^2-|r_h|^2 & 0 & 0\\
      |r_v|^2-|r_h|^2 & |r_v|^2+|r_h|^2 & 0 & 0\\
      0 & 0 & 2\,\Re(r_vr_h^*) & -2\,\Im(r_vr_h^*)\\
      0 & 0 & 2\,\Im(r_vr_h^*) & 2\,\Re(r_vr_h^*)
   \end{bmatrix}.

As for scattering, the matrix between the meridional bases of the two rays is
:math:`\mathbf R_F` between a rotation from the incident basis to
:math:`(\hat p,\hat s)` and one from :math:`(\hat p,\hat s)` to the outgoing
basis.  For a horizontal surface both rotations vanish.

A perfect conductor has :math:`r_v=1` and :math:`r_h=-1`, so
:math:`\mathbf R_F=\operatorname{diag}(1,1,-1,-1)`.  The reversal of circular
polarization by a mirror is part of this matrix, and the reflected Stokes
vector receives no further change of sign.

The surface emits what the reflection lacks of a blackbody,
:math:`(\mathbf 1-\mathbf R)\vec B` for the Planck vector :math:`\vec B`.

.. _Sec Polarization reflectance without phase:

Reflectances without phase
**************************

Some surface descriptions give only the power reflectances :math:`|r_v|^2` and
:math:`|r_h|^2`: a single scalar reflectance, or the emissivities
:math:`1-|r_v|^2` and :math:`1-|r_h|^2` of empirical models such as TESSEM and
TELSEM.  They lack the phase :math:`\delta` of

.. math::

   r_vr_h^* = |r_v||r_h|\,e^{i\delta},

which sets the :math:`U` and :math:`V` block of :math:`\mathbf R_F`.  ARTS takes
:math:`\delta=\pi` for them, which makes the block
:math:`-|r_v||r_h|\operatorname{diag}(1,1)`.  This is the phase of any surface at
normal incidence, which cannot tell :math:`\hat v` from :math:`\hat h`, so that
:math:`r_v=-r_h`, and of a loss-free dielectric up to the Brewster angle.  A
scalar reflectance :math:`R` is then the isotropic mirror
:math:`R\operatorname{diag}(1,1,-1,-1)`.  The coupling of :math:`U` and
:math:`V` by an absorbing surface cannot be represented without the phase.
