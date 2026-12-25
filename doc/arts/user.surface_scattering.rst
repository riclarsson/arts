.. _Sec Surface scattering user:

Surface scattering model
########################

ARTS represents the surface lower boundary of radiative transfer with a fully
polarimetric BRDF framework.  The physics — the boundary condition, the model
closed forms, Kirchhoff consistency, and the units convention — is developed
in :doc:`concept.surface_scattering`; the implementation is in
:doc:`dev.surface_scattering`.  This page describes the interface: what to
build, where to put it, and how to wire the agendas.

The four ingredients
********************

Using the framework requires four things:

1. **Models** — instances of the surface scattering model classes, collected
   in the workspace variable :attr:`~pyarts3.workspace.Workspace.surf_models`
   (a :class:`~pyarts3.arts.MapOfSurfaceScatteringModel`).
2. **Properties** — the surface parameters that the models read, such as a
   reflectivity, stored in
   :attr:`~pyarts3.workspace.Workspace.surf_spectral_field` or
   :attr:`~pyarts3.workspace.Workspace.surf_field`.
3. **Masks** — per-model surface weights stored in
   :attr:`~pyarts3.workspace.Workspace.surf_field` under
   :class:`~pyarts3.arts.SurfacePropertyTag` keys *equal to the model names*.
4. **Agendas** — the ``SurfaceScatteringModel`` options of
   ``spectral_rad_surf_agenda``, which chain the scattering methods and
   call ``spectral_rad_incoming_agenda`` and
   ``spectral_rad_closed_surf_agenda`` for the incoming radiance and the
   surface emission.

.. graphviz::

  digraph g {
    bgcolor="#00000000";
    rankdir = "TD";
    ratio = auto;
    node [ color = "#0271BB" fontcolor = "white" style = "filled,rounded" shape = "rectangle" ];
    "models" [ label = "surf_models" style = "filled" ];
    "named lookup" [ label = "surf_models[name]" shape = "ellipse" ];
    "weighting" [ label = "surf_models.weighting_option" shape = "ellipse" ];
    "masks" [ label = "surf_field[SurfacePropertyTag(name)]" shape = "ellipse" ];
    "properties" [ label = "surf_spectral_field[property] or surf_field[property]" shape = "ellipse" ];
    "model classes" [ label = "Lambertian / Hapke / RPV / RossLi / CoxMunk /\nFresnel / FlatScalar / Tessem / Telsem" ];
    "raw weight" [ label = "mask value at the hit point" ];
    "agenda" [ label = "spectral_rad_surf_agenda" style = "filled" ];
    "models" -> "named lookup" [ arrowhead = "none" ];
    "models" -> "weighting" [ arrowhead = "none" ];
    "named lookup" -> "model classes";
    "properties" -> "model classes";
    "masks" -> "raw weight";
    "raw weight" -> "weighting";
    "weighting" -> "agenda";
  }

The scattering models
*********************

Most models hold the names of the properties that they read (see
`Surface properties`_).  The last two are empirical models of microwave
emissivity (see :ref:`Sec Empirical microwave surface emissivity`).  The equations are in
:doc:`concept.surface_scattering`:

.. list-table::
   :header-rows: 1

   * - Class
     - Physics
     - Attributes
   * - :class:`~pyarts3.arts.LambertianSurfaceScatterer`
     - Diffuse, isotropic; reflectivity :math:`r(\nu)`
     - ``reflectivity``, the name of :math:`r`
   * - :class:`~pyarts3.arts.HapkeSurfaceScatterer`
     - Diffuse; soil of particles with an opposition effect
     - ``opposition_amplitude``, ``opposition_width`` and
       ``single_scat_albedo``, the names of :math:`B_0`, :math:`h` and :math:`w`
   * - :class:`~pyarts3.arts.RPVSurfaceScatterer`
     - Diffuse; soil and vegetation of Rahman, Pinty and Verstraete
     - ``rho0``, ``kappa``, ``asymmetry`` and ``hotspot``, the names of
       :math:`\rho_0`, :math:`k`, :math:`g` and :math:`h`
   * - :class:`~pyarts3.arts.RossLiSurfaceScatterer`
     - Diffuse; vegetation of the Ross-Thick and Li-Sparse kernels
     - ``isotropic``, ``volumetric``, ``geometric`` and ``hotspot_angle``, the
       names of :math:`f_\text{iso}`, :math:`f_\text{vol}`,
       :math:`f_\text{geo}` and :math:`\alpha_0` (in degrees)
   * - :class:`~pyarts3.arts.CoxMunkSurfaceScatterer`
     - Diffuse, polarized; the rough sea of Cox and Munk
     - ``wind_speed``, ``refractive_index`` and, if the water absorbs,
       ``refractive_index_imag``, the names of :math:`v` and the parts of the
       refractive index, and ``shadowing`` (a :class:`bool`, default True)
   * - :class:`~pyarts3.arts.FresnelSurfaceScatterer`
     - Specular; refractive index :math:`n_2(\nu)` under medium :math:`n_1`
     - ``refractive_index`` and, if the surface absorbs,
       ``refractive_index_imag``, the names of the parts of :math:`n_2`, and
       ``n1`` (a :class:`float`, or None for the refractive index of the ray
       path at the surface, which is the default)
   * - :class:`~pyarts3.arts.FlatScalarSurfaceScatterer`
     - Specular; angle-independent reflectance :math:`R(\nu)`
     - ``reflectivity``, the name of :math:`R`
   * - :class:`~pyarts3.arts.TessemSurfaceScatterer`
     - Specular; ocean emissivity of TESSEM
     - ``neth`` and ``netv``; reads the surface temperature, ``"wind speed"``
       and ``"salinity"`` from ``surf_field``
   * - :class:`~pyarts3.arts.TelsemSurfaceScatterer`
     - Specular; land emissivity of TELSEM
     - ``atlas``, and ``max_distance`` (a :class:`float`, default -1.0)

Surface properties
******************

A property lives in one of the two surface fields, under a name of your choice:

- :attr:`~pyarts3.workspace.Workspace.surf_spectral_field` holds properties that
  depend on frequency, latitude, and longitude.
- :attr:`~pyarts3.workspace.Workspace.surf_field` holds properties that are the
  same at all frequencies.

A model looks its name up in both fields.  It is an error if neither field has
the property, or if both have it, and the error lists all such properties.  The data types of the fields, their
interpolation, and their extrapolation are described in :doc:`user.surf_field`.

The properties are evaluated at the surface hit point for every frequency of the
simulation ``freq_grid``, so the frequencies of the data need not be those of the
simulation.  Reflectivities must be in [0, 1], and refractive indices and ``n1``
must be positive.  Anything else is an error.

Adding a model with its values
******************************

One call adds a model and the values of its parameters:

.. code-block:: python

  ws.surf_fieldPlanet(option="Earth")

  ws.surf_modelsAddLambertian(name="ground", reflectivity=0.3)
  ws.surf_modelsAddCoxMunk(name="ocean", wind_speed=7.0, refractive_index=5.0, refractive_index_imag=2.7)

These methods add a model in this way:
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddLambertian`,
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddFlatScalar`,
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddFresnel`,
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddCoxMunk`,
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddHapke`,
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddRPV`, and
:meth:`~pyarts3.workspace.Workspace.surf_modelsAddRossLi`.

- **The values.**  A number and a :class:`~pyarts3.arts.GeodeticField2` go to
  ``surf_field``, and a :class:`~pyarts3.arts.SpectralGeodeticField3` goes to
  ``surf_spectral_field``.  All parameters have to be given.
- **The names.**  A property is named by the model and the parameter, with spaces,
  such as ``"ocean wind speed"``.  Use this name to change it or to retrieve it:

  .. code-block:: python

    ws.surf_field["ocean wind speed"] = 9.0
    ws.jac_targetsAddSurface(target="ocean wind speed", d=0.1)

- **Again.**  A second call with the same ``name`` replaces the model and the values.
- **The planet comes first.**  The methods that initialize ``surf_field`` remove its
  properties.

Everything else, such as two models that share a property, is set up in the steps below.

Building models and registering them
************************************

.. code-block:: python

  import numpy as np
  import pyarts3 as pa
  arts = pa.arts

  # A diffuse Lambertian surface, whose reflectivity depends on frequency
  lambert = arts.LambertianSurfaceScatterer("land reflectivity")
  ws.surf_spectral_field["land reflectivity"] = arts.SpectralGeodeticField3(
      data=np.array([[[0.1]], [[0.3]]]),
      grid_names=["frequency", "latitude", "longitude"],
      grids=[[20e9, 200e9], [0.0], [0.0]],
  )

  # A specular water-like surface, with the same refractive index at all frequencies
  water = arts.FresnelSurfaceScatterer("water refractive index")
  ws.surf_field["water refractive index"] = 2.7

  ws.surf_models = arts.MapOfSurfaceScatteringModel()
  ws.surf_models.add("land", lambert)
  ws.surf_models.add("water", water)

The map behaves like a :class:`dict`: ``ws.surf_models["land"]``,
``ws.surf_models["land"] = …``, ``"land" in ws.surf_models``,
``len(…)``, and iteration over ``(name, model)`` pairs all work.

Reading the properties from files
*********************************

:meth:`~pyarts3.workspace.Workspace.surf_fieldRead` reads the properties that the
models name, and the temperature and the elevation of the surface, from ARTS XML
files:

.. code-block:: python

  ws.surf_models["ocean"] = arts.CoxMunkSurfaceScatterer("wind speed", "refractive index")

  ws.surf_fieldPlanet(option="Earth")
  ws.surf_fieldRead(basename="my/surface/")
  ws.surf_field["wind speed"] = 7.0  # Instead of that of the file

Here it looks for ``t.xml``, ``h.xml``, ``wind speed.xml`` and
``refractive index.xml`` in ``my/surface/``.

- **The models come first.**  They tell which files to read.
- **The data tells the field.**  Data with a frequency grid, and
  :class:`~pyarts3.arts.SurfaceSpectralData`, are for ``surf_spectral_field``.  A
  number, data on a latitude and longitude grid, and
  :class:`~pyarts3.arts.SurfaceData` are for ``surf_field``.
- **The last statement decides.**  A file replaces what either field has of that
  name, and what is set afterwards replaces the file.
- **Nothing is made up.**  A property without a file is left as it is.  If it is
  not set in another way, the calculation stops with an error.  It is also an error
  if none of the files exist.
- **Extrapolation is as when the data is set by hand**, see :doc:`user.surf_field`.
  A file with a :class:`~pyarts3.arts.SurfaceData` or a
  :class:`~pyarts3.arts.SurfaceSpectralData` has settings of its own.
- **Masks are not read.**  Set them as below.

Surface masks and weighting
***************************

Each model's raw weight at a surface hit point is the value of
``surf_field`` under the :class:`~pyarts3.arts.SurfacePropertyTag` whose string
equals the model's name in the map.  **The tag name and the map key must
match**; a model with no matching tag has weight 0 everywhere.  Any
:class:`~pyarts3.arts.SurfaceData` representation works — a constant, a
:class:`~pyarts3.arts.GeodeticField2`, or a Python callable of ``(lat, lon)``
(see :doc:`user.surf_field`):

.. code-block:: python

  ws.surf_field[arts.SurfacePropertyTag("land")]  = 1.0
  ws.surf_field[arts.SurfacePropertyTag("water")] = lambda lat, lon: abs(lat) / 90.0

Masks must be non-negative; negative values abort with a user error.

A model is only used where its weight is not zero, so it needs data only there.
An ocean and a land model can share a surface, although the TELSEM atlas has no
ocean:

.. code-block:: python

  ws.surf_models.add("ocean", arts.TessemSurfaceScatterer(neth, netv))
  ws.surf_models.add("land", arts.TelsemSurfaceScatterer(atlas))
  ws.surf_field["ocean"] = lambda lat, lon: 1.0 * (lon < 0.0)
  ws.surf_field["land"]  = lambda lat, lon: 1.0 * (lon >= 0.0)

The raw masks become model weights through ``surf_models.weighting_option``
(:class:`~pyarts3.arts.MapOfSurfaceScatteringModel.Weighting`):

``Maximum`` (default)
  Winner takes all: the model(s) with the largest mask value get weight 1
  (split equally on ties), all others 0.  *All-zero masks give every model
  weight 1/N* — a full blend, not zero.

``Average``
  Mask-weighted average: the raw masks normalized to sum 1.  *All-zero masks
  give all-zero weights* — no scattering and no surface emission at that
  point.

.. warning::

   The all-zero mask behaves *differently* between the two options.  Under
   ``Average`` a zero mask switches the surface off entirely; under
   ``Maximum`` it blends all models equally.  If your surface vanishes or
   behaves strangely at points where the masks are zero, this is why.

Retrieving surface properties
*****************************

The scattering methods add the derivatives by the surface properties to the
Jacobian.  Target a property in the field that holds it:

.. code-block:: python

  ws.measurement_sensorsInit()  # and the sensors
  ws.jac_targetsInit()
  ws.jac_targetsAddSurfaceSpectral(target="land reflectivity")
  ws.jac_targetsAddSurface(target="water refractive index")
  ws.jac_targetsAddSurface(target="wind speed", d=0.1)  # for TESSEM
  ws.jac_targetsAddSurface(target="land")               # the mask
  ws.jac_targetsFinalize()

- The derivatives of the Lambertian, Fresnel, and flat scalar models are analytical.
- The derivatives of TESSEM, by the surface temperature, the wind speed, and the
  salinity, are difference quotients with the perturbation ``d`` of the target.
- TELSEM reads no surface property and has no derivatives.
- The derivatives by the masks are those of the weights of ``Average``.  They are
  zero with ``Maximum``.  A model whose mask is zero at a point still has a
  derivative by it, so with a mask as target the model needs data there too.
- A retrieval that takes a reflectivity outside [0, 1] stops with an error.
- The derivative by the elevation does not include the change of the normal.

See :doc:`user.oem` for how to retrieve the targets.

Agenda wiring
*************

The full setup for a sun-lit surface — every line is load-bearing:

.. code-block:: python

  ws.spectral_rad_space_agendaSet(option="SunOrCosmicBackground")  # without this the sun contributes exactly nothing
  ws.spectral_rad_incoming_agendaSet(option="Emission")
  ws.spectral_rad_closed_surf_agendaSet(option="Blackbody")
  ws.ray_path_obs_agendaSetGeometric()  # drives the refraction-aware sun-path search
  ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModel")
  ws.spectral_rad_obs_agendaSet(option="PathAndRadiance")
  ws.spectral_rad_path_agendaSet(option="Emission")

The ``SurfaceScatteringModel`` options of ``spectral_rad_surf_agenda``
chain the scattering methods for you:

.. list-table::
   :header-rows: 1

   * - Option
     - Chain
     - Use for
   * - ``SurfaceScatteringModel``
     - Init + Diffuse + Specular + DiffuseDirect + SpecularDirect, with the
       sun and emission de-duplicated
     - Sky **and** sun beams, each counted exactly once
   * - ``SurfaceScatteringModelNoDirect``
     - Init + Diffuse + Specular (no sun beams)
     - Passive thermal-IR / microwave, no sun
   * - ``SurfaceScatteringModelSpecularOnly``
     - Init + Specular
     - Surfaces of only Fresnel, flat scalar, TESSEM and TELSEM models, which
       are mirrors.  A diffuse model is an error
   * - ``SurfaceScatteringModelDirectOnly``
     - Init + DiffuseDirect + SpecularDirect (sun beams only)
     - Cheap optical glint / solar reflection only

The ``…Diffuse`` method additionally requires the quadrature grids
:attr:`~pyarts3.workspace.Workspace.zen_grid`,
:attr:`~pyarts3.workspace.Workspace.az_grid` and their weights
:attr:`~pyarts3.workspace.Workspace.zen_grid_weights`,
:attr:`~pyarts3.workspace.Workspace.az_grid_weights`; the ``Direct`` methods
require :attr:`~pyarts3.workspace.Workspace.suns` and
``ray_path_obs_agenda``.  A mirror needs neither:

.. code-block:: python

  ws.surf_models = arts.MapOfSurfaceScatteringModel()
  ws.surf_models.add("water", arts.FresnelSurfaceScatterer("water refractive index"))
  ws.surf_field["water"] = 1.0
  ws.surf_field["water refractive index"] = 2.7
  ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelSpecularOnly")

The options ``Blackbody`` and ``Transmission`` do not use ``surf_models``.

The quadrature grids
********************

The weights are applied verbatim, pairwise per direction — they must carry the
projected solid angle (see :ref:`Sec Surface scattering concept`).  Two
working recipes:

.. code-block:: python

  # Plain solid-angle hemisphere: weights sin(za) dza daa, sums to ~2*pi sr
  za = np.arange(1, 180, 2.0)
  aa = np.arange(0, 360, 2.0)
  ws.zen_grid = arts.ZenGrid(za.tolist())
  ws.az_grid  = arts.AziGrid(aa.tolist())
  ws.zen_grid_weights = arts.ZenGrid((np.sin(np.radians(za)) * np.radians(2.0)).tolist())
  ws.az_grid_weights  = arts.AziGrid(np.full(len(aa), np.radians(2.0)).tolist())

Or a cosine-hemisphere scheme whose weights already include the
:math:`\cos\theta` factor and sum to 1, which makes the scattered term a
direct weighted average of the incoming radiance.

.. note::

   On tilted surfaces extend ``zen_grid`` beyond 90°: the horizon gate uses
   the *actual* surface normal, and directions made visible by the tilt have
   zenith angles above 90° in surface coordinates.  A grid capped at 90°
   silently drops them.

   A coarse quadrature cannot resolve the ~0.5° solar disc.  Sunlight reaches
   the surface through the quadrature only by accident; use the ``Direct``
   methods (or the full option) for the sun.

Hand-written chains
*******************

Inside a ``@pa.workspace.arts_agenda`` bound to ``spectral_rad_surf_agenda``
you may chain the five methods —
:meth:`~pyarts3.workspace.Workspace.spectral_radSurfaceScatteringInit`,
``…Diffuse``, ``…Specular``, ``…DiffuseDirect``, ``…SpecularDirect`` — freely,
but then you own the de-duplication yourself:

- Run ``Init`` exactly once, at the top of the chain.  It sizes and zeroes
  ``spectral_rad`` / ``spectral_rad_jac``; every other method only adds.
  Omitting it raises a descriptive error.
- Set ``exclude_suns = 1`` on ``Diffuse``/``Specular`` whenever a ``Direct``
  method is in the same chain; keep it 0 otherwise, or the sun vanishes from
  the hemispheric route.
- Set ``include_emission = 0`` on the ``Direct`` methods whenever their
  non-``Direct`` counterpart is in the same chain; otherwise the emission is
  added twice.

With these set correctly, the identity
``full = NoDirect + DirectOnly − one emission term`` holds to machine
precision whenever no traced direction contains a sun — a useful regression
check.

.. seealso::

   ``examples/7-surface-scattering-properties/`` contains runnable checkerboard
   scenes (pure surface, with atmospheric LUTs, IR, and camera variants).

.. _Sec Surface scattering models in the solvers:

The models below DISORT and VDISORT
***********************************

The multiple scattering solvers use the same models, masks, and properties as
their lower boundary.  There is nothing to select: set up the surface, and the
solvers use it.

.. code-block:: python

  ws.surf_modelsAddLambertian(name="ground", reflectivity=0.3)

  ws.disort_settings_agendaSetup()
  ws.disort_spectral_rad_fieldProfile()

  ws.vdisort_settings_agendaSetup()
  ws.vdisort_spectral_rad_fieldProfile()

A surface without models, which is the default, does not scatter.  It emits as a
blackbody of the surface temperature, and with models it emits what they do not
reflect.  The setting ``surf_setting="SurfaceScatteringModel"`` leaves out the
emission, and ``surf_setting="None"`` the whole surface.  In an agenda of your own,
call ``vdisort_settingsSurfaceScatteringModel`` or
``disort_settingsSurfaceScatteringModel`` after the sun is set.

- **All models work in both solvers.**  VDISORT uses the full matrices of the
  models.  DISORT uses only the reflection of intensity into intensity, which
  for a Fresnel surface is the mean of the two polarizations.
- **The ground is horizontal.**  The solvers are plane-parallel, so the slope of
  the surface is ignored.  The masks and the properties are those at the lowest
  point of the ray path.
- **No mirror below a sun.**  The solvers cannot represent the mirror image of
  the sun's beam.  It is an error to combine a specular model with a sun above
  the horizon.  Diffuse models reflect the sun.
- **A model needs a weight.**  It is an error if there are models but none has a
  weight at the position.
- **Set the number of Fourier modes.**  Reflection that depends on the azimuth
  needs a ``fourier_mode_dimension`` above 1, and more modes the narrower the
  glint or the hot spot is.  The gin ``azimuth_quadrature_points`` sets how
  finely the azimuth is sampled for the modes.
- **Keep constant properties in** ``surf_field``.  The reflection is computed at
  every frequency if a model reads a property from ``surf_spectral_field``, and
  otherwise only once.  This matters for the rough sea and the land surfaces
  with many frequencies.
- **User directions of the cores.**  The solver classes in ``arts.disort`` and
  ``arts.vdisort`` take the surface as a ``SurfaceReflection``, and a
  calculation at user angles needs the reflection into these too.
  ``SurfaceReflection.from_surf_models`` computes both.  Reflection that is not
  one of the models can be given as arrays of its Fourier modes instead.
- **No Jacobian.**  The solvers give no derivatives by the surface properties.

See :doc:`user.disort` for the solvers.

Gotchas
*******

.. admonition:: Debugging traps seen in practice

   - **Emission double count**: a hand-written chain pairing a non-``Direct``
     method with its ``Direct`` counterpart without ``include_emission = 0``
     doubles the surface emission.
   - **Sun double count**: the same chain without ``exclude_suns = 1``
     doubles the sun; the reverse mistake — ``exclude_suns = 1`` under
     ``NoDirect`` — deletes the sun entirely.
   - **Zero masks** behave differently under ``Maximum`` (full blend) and
     ``Average`` (surface off); negative masks abort.
   - **Weight convention**: pure ``sin(za) dza daa`` weights reflect a
     uniform radiance field with effective reflectance :math:`2\pi r`, not
     :math:`r`.  The weights must carry the projected solid angle.
   - **``zen_grid`` capped at 90°** silently loses the tilted-surface
     horizon.
   - **No sun without ``SunOrCosmicBackground``**: the ``Direct`` methods
     trace the sun through ``spectral_rad_incoming_agenda``; if the space
     agenda of that chain does not know the sun, the beam radiance is zero.
   - **No derivative by the masks under** ``Maximum``: a retrieval of masks
     needs ``Average``.
   - **``max_stepsize`` dividing ``toa`` exactly** (default 1000 m) can land a
     geometric path point a few 1e-10 m above the TOA, which the atmospheric
     field rejects.  Nudge either value if you hit this.
   - **XML round-trip gaps**: ``weighting_option`` is not serialised; re-set
     it after loading from XML.
