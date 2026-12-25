.. _Sec Surface scattering dev:

Surface scattering framework development
########################################

This page describes the implementation of the surface scattering framework:
where the code lives, the contract a model must satisfy, how to add a new
model, and how the methods and agendas are assembled.  The physics is in
:doc:`concept.surface_scattering`, the interface in
:doc:`user.surface_scattering`.

Where the code lives
********************

.. list-table::
   :header-rows: 1

   * - Concern
     - File(s)
   * - Model bodies
     - ``src/core/surface_scattering/{lambertian,hapke,rpv,ross_li,cox_munk,fresnel,flat_scalar,empirical}.{h,cc}``
   * - Mirror direction, incidence angle, polarization rotation, and the
       tensors of a specular model
     - ``src/core/surface_scattering/specular.{h,cc}``
   * - Directions about the surface normal, polarization rotation, and the
       tensors of a diffuse model with a BRDF
     - ``src/core/surface_scattering/diffuse.{h,cc}``
   * - Lookup of the parameters of a model in the surface fields, and the keys
       of their derivatives
     - ``src/core/surface_scattering/surface_parameter.{h,cc}``
   * - The surface fields
     - ``src/core/surface/{surf,surf_spectral_field}.{h,cpp}``
   * - Variant type, named map, weighting, blending
     - ``src/core/surface_scattering/surface_scattering_model.{h,cc}``
   * - The models as the horizontal ground of a plane-parallel solver
     - ``src/core/surface_scattering/horizontal_surface.{h,cc}``
   * - Output tensor types
     - ``src/core/surface_scattering/surface_scattering_properties.h``
   * - Workspace method implementations
     - ``src/m_surface.cc``
   * - Method registry (in/out/gin declarations)
     - ``src/workspace_methods.cpp``
   * - Agenda contracts and option enums
     - ``src/workspace_agendas.cpp``
   * - Predefined option → method chains and gin presets
     - ``src/workspace_agenda_creator.cpp``
   * - Python bindings of the models and the map
     - ``src/python_interface/py_surface_scattering.cpp``
   * - Tests
     - ``tests/core/surf/`` (collected by ``collect_test_subdir()``)

The source files are enumerated in ``src/core/surface_scattering/CMakeLists.txt``
(not globbed) — a new model source must be added there.

The properties contract
***********************

Every model answers one question — *what are your scattering properties at
this point, for these frequency and angle grids?* — via a const member with a
fixed signature:

.. code-block:: cpp

   SurfaceScatteringModelProperties
   get_surface_scattering_model_properties(
       const SurfacePoint& surf_point,
       const SurfaceSpectralField& surf_spectral_field,
       Numeric lat, Numeric lon, Numeric n_above,
       const AscendingGrid& f_grid,
       const Vector& za_inc_grid, const Vector& aa_inc_grid,
       const Vector& za_scat_grid, const Vector& aa_scat_grid,
       const std::vector<SurfaceParameter>& derivatives = {}) const;

The return type, ``surface_scattering::SurfaceScatteringModelProperties``,
holds four ``std::optional`` components:

.. list-table::
   :header-rows: 1

   * - Component
     - Type and dimensions
   * - ``brdf_matrix_diffuse`` / ``brdf_matrix_specular``
     - ``BRDFMatrix`` = ``MuelmatTensor5``,
       ``[nf, nza_inc, naa_inc, nza_scat, naa_scat, 4, 4]``
   * - ``emissivity_vector_diffuse`` / ``emissivity_vector_specular``
     - ``EmissivityVector`` = ``MuelmatTensor3``,
       ``[nf, nza_scat, naa_scat, 4, 4]``

A model fills only the pair of its own family and leaves the other pair
``std::nullopt``; consumers read a missing component as a zero contribution.
The struct supports ``operator+=`` (accumulating across models) and
``operator*=`` (applying the blend weight).

A model holds no data that could be retrieved, only the names of the surface
properties that it reads, and its member ``parameters`` lists them.
``model_parameters`` looks these names up in the two surface fields and gives the
values on ``f_grid`` and the keys of the properties.  ``surf_fieldRead`` and the error
for missing properties use the same list, so a name that is left out of it is
neither read nor reported.

``derivatives`` lists the surface properties to differentiate by.  The member
``derivatives`` of the result has one ``SurfaceScatteringModelProperties`` for each
of them, in the same order.  A model fills the components that depend on the
property and leaves the others ``std::nullopt``, which means no dependence.  A
derivative is by the value of the property at the point; the methods in
``m_surface.cc`` distribute it to the state vector.  ``SurfaceParameter::d`` is the
perturbation of the target, for models without an analytical derivative.

``n_above`` is the refractive index of the medium that the radiation propagates
in at the surface.  The callers give that of the ray path.

``surf_point.normal`` is the normal of the possibly tilted ground.  The angle of
incidence and the polarization follow from it, never from the zenith angle
alone.  ``SpecularReflection`` has both for the ray that a mirror reflects into
a direction, and ``mirror_los`` is where that ray comes from.  The specular BRDF
is that of this pair of directions, for all incoming directions of the grid.

Another member, ``dependence``, tells whether the reflection changes with
frequency and with the azimuth between the rays.  The solvers compute the
reflection at all frequencies and at many azimuths, and leave out what would only
repeat the same numbers.  A model that says it does not depend on something that
it does depend on gives wrong results there, so say it depends if in doubt.
``in_spectral_field`` tells whether a property that the model reads depends on
frequency.

The map dispatches structurally, not by name
********************************************

``MapOfSurfaceScatteringModel`` visits the variant with a generic lambda
wrapped in a ``static_assert``:

.. code-block:: cpp

   static_assert(requires {
                   model.get_surface_scattering_model_properties(
                       surf_point, surf_spectral_field, lat, lon, n_above, f_grid,
                       za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid,
                       derivatives);
                 },
                 "Every surface scattering model variant member must implement "
                 "get_surface_scattering_model_properties");

Any variant alternative that satisfies the contract compiles; any that does
not fails at compile time with a named error.  Consequently **adding a model
requires no edit** to ``m_surface.cc``, to the five workspace methods, or to
any registry file.

The map adds the derivatives by the masks, so a model does not have to know them.

Adding a new scattering model
*****************************

1. Write the struct under ``src/core/surface_scattering/`` with the members
   above, returning the tensor pair of your family at the requested shapes.
   Hold the names of the surface properties that it reads as ``String`` members,
   list them in ``parameters``, and get their values from ``model_parameters``.  A specular model only has to give
   its reflectance in the plane of incidence, and the derivatives of that, as a
   function of the incidence angle.  ``specular_properties`` turns them to the
   polarization of the rays and makes the emissivity complementary.  A diffuse
   model likewise only has to give its BRDF per steradian and the derivatives of
   that, and ``diffuse_properties`` does the rest.  Add the source to
   ``CMakeLists.txt``.
2. Append the type to the ``SurfaceScatteringModel`` ``std::variant`` in
   ``surface_scattering_model.h`` and add a global ``using`` alias (mirroring
   the existing ones).
3. Add a ``std::formatter`` specialisation — without it the model is invisible
   to Python ``print`` — and an ``xml_io_stream`` specialisation with a unique
   ``type_name``.  The variant XML machinery requires default-constructibility
   and enforces it at compile time.
4. Register a ``py::class_`` in ``py_surface_scattering.cpp`` and call
   ``generic_interface(…)`` on it — the nanobind variant caster converts only
   registered alternatives, so an unregistered model cannot be passed to
   ``surf_models.add``.
5. Rebuild.  The model is immediately usable from Python; add a per-model unit
   test under ``tests/core/surf/``.

The model is complete with these steps.  The following ones are optional but
strongly recommended for a model that names its properties.  They let the user set
the model and the values of its properties in one call:

1. Add a ``surf_modelsAdd…`` function to ``m_surface.cc``.  Name the properties
   with ``SurfaceParameterSetter``, so that they are called the same way as those
   of the other models.
2. Add its record to ``workspace_methods.cpp`` with ``surf_model_method``.  It has
   no default values: the user gives all parameters.
3. Add the method to ``tests/core/surf/surf_models_add.py`` and to the list in
   :doc:`user.surface_scattering`.

Methods, agendas, and the de-duplication gin
********************************************

The five workspace methods are declared in ``src/workspace_methods.cpp`` and
implemented in ``src/m_surface.cc``:

.. list-table::
   :header-rows: 1

   * - Method
     - Samples
     - Gin (default)
   * - ``spectral_radSurfaceScatteringInit``
     - — (sizes and zeroes the outputs)
     - none
   * - ``spectral_radSurfaceScatteringDiffuse``
     - ``zen_grid`` × ``az_grid`` quadrature
     - ``exclude_suns`` (0)
   * - ``spectral_radSurfaceScatteringSpecular``
     - single mirror direction (no quadrature)
     - ``exclude_suns`` (0), ``specular_only`` (0)
   * - ``spectral_radSurfaceScatteringDiffuseDirect``
     - one delta beam per sun
     - ``angle_cut`` (0.0), ``refinement`` (1), ``include_emission`` (1)
   * - ``spectral_radSurfaceScatteringSpecularDirect``
     - sun disc test on the mirror direction
     - ``angle_cut`` (0.0), ``refinement`` (1), ``include_emission`` (1)

All scattering methods read ``freq_grid``, ``atm_field``, ``surf_field``,
``subsurf_field``, ``surf_spectral_field``, ``surf_models``, ``jac_targets``,
``ray_point``, ``suns``, and both sub-agendas; the ``Direct`` methods additionally require
``ray_path_obs_agenda`` for the refraction-aware sun-path search (the
same iterative solver as ``sun_pathFromObserverAgenda`` with ``just_hit = 1``;
``angle_cut`` and ``refinement`` are its control parameters).

The predefined agenda options are assembled in
``get_spectral_rad_surf_agenda`` in ``src/workspace_agenda_creator.cpp``:

- ``SurfaceScatteringModel``: Init, then Diffuse and Specular with
  ``SetWsv("exclude_suns", Index{1})``, then DiffuseDirect and SpecularDirect
  with ``SetWsv("include_emission", Index{0})``.
- ``SurfaceScatteringModelNoDirect``: Init + Diffuse + Specular at gin
  defaults.
- ``SurfaceScatteringModelDirectOnly``: Init + DiffuseDirect + SpecularDirect
  at gin defaults.
- ``SurfaceScatteringModelSpecularOnly``: Init, then Specular with
  ``specular_only`` set, so that a diffuse part is an error and not lost, and with
  an empty list of suns, as it excludes none.

``AgendaCreator::add(name, SetWsv(...))`` encodes a gin preset as a
``@``-prefixed named-input entry in the finalized agenda (``named_input_prefix
= '@'``) — filter ``@``- and ``_``-prefixed method names when comparing chains
name-by-name.

DISORT and VDISORT
******************

``HorizontalSurface`` is the surface of the map at a position as the two
solvers need it, with the normal of horizontal ground.  It tells whether there
is a diffuse and a specular part, and gives both at one frequency: the BRDF per
steradian from the solver's streams and the beam into given directions at a list
of azimuths, and the reflection matrix of the mirror.  It converts between the
conventions of the models and of the solvers (see :doc:`concept.disort`), so a
model does not know of the solvers.

``fourier_reflection`` of each solver, in
``src/core/disort-cpp/{disort,vdisort}_surface.h``, expands this in the Fourier
modes of that solver.  It is the only way from a surface model into the solvers,
which have no surfaces of their own.  The workspace methods
``disort_settingsSurfaceScatteringModel`` and
``vdisort_settingsSurfaceScatteringModel`` store its result in the settings, and
``SurfaceReflection.from_surf_models`` gives it to Python.  A new model therefore
works in both solvers without further code.

The reflection by a surface that does not depend on frequency differs between
frequencies only by the direct beam.  ``HorizontalSurface::first_alike`` finds the
frequencies that need a calculation of their own, and the methods copy the rest.

Tests
*****

Run with ``ctest --test-dir build -R 'tests.core.surf'``.  The layout under
``tests/core/surf/``:

- **Model unit tests** call ``get_surface_scattering_model_properties``
  directly on a model or the map and assert tensor shapes and closed-form
  values: ``lambertian_scatterer_field.py``, ``fresnel_surface_scatterer.py``,
  ``flat_scalar_surface_scatterer.py``, ``interp_extrapolation.py``,
  ``map_weighting_option.py``.  This is the cheapest way to test a new model —
  no workspace, no agendas.
- **Per-method tests** with closed-form radiance checks:
  ``spectral_rad_surface_scattering_{diffuse,specular,diffuse_direct,specular_direct}.py``.
- **The empirical models against their networks and atlas**, and mixed by masks:
  ``empirical_emissivity.py`` and ``empirical_surface_models.py``.
- **Specular models against the reflection of electric fields** on slopes:
  ``specular_reflection_of_fields.py``.
- **The BRDF models against DISORT 4**, and their Fourier modes in the solvers:
  ``brdf_models.py``.
- **Jacobians against perturbed surface fields**, and a retrieval of a
  reflectivity spectrum: ``surface_scattering_model_jacobian.py``.
- **DISORT and VDISORT against ray tracing** above the same models:
  ``tests/core/disort/surface-models.py``.
- **Chaining and option tests**: ``spectral_rad_surface_scattering_chain.py``,
  ``spectral_rad_surface_scattering_predefined_agendas.py``,
  ``spectral_rad_surface_scattering_sun_double_count.py``.
- **Sub-surface coupling**: ``spectral_radiance_subsurface.py`` and the
  ``spectral_radiance_jacobian_subsurface*.py`` family.

Known serialization gaps
************************

- ``MapOfSurfaceScatteringModel`` XML I/O writes only the models;
  ``weighting_option`` is not serialised.

This is a candidate fix rather than intended behavior — extend the
corresponding ``xml_io_stream`` specialisation if you depend on it.
