.. _Sec Empirical microwave surface emissivity:

Empirical microwave surface emissivity
#######################################

ARTS provides the TESSEM2 and TELSEM2 empirical microwave emissivity models as
the surface scattering models :class:`~pyarts3.arts.TessemSurfaceScatterer` and
:class:`~pyarts3.arts.TelsemSurfaceScatterer` of ``surf_models``, which can mix
ocean and land by masks (see :doc:`user.surface_scattering`).  Load their model
data with :class:`~pyarts3.arts.TessemNN` or
:class:`~pyarts3.arts.TelsemAtlas`, or with the corresponding workspace ASCII
reader methods:

.. code-block:: python

  ws.surf_models = arts.MapOfSurfaceScatteringModel()
  ws.surf_models.add("ocean", arts.TessemSurfaceScatterer(neth, netv))
  ws.surf_field["ocean"] = 1.0
  ws.surf_field["t"] = 285.0
  ws.surf_field["wind speed"] = 7.0
  ws.surf_field["salinity"] = 0.035
  ws.spectral_rad_surf_agendaSet(option="SurfaceScatteringModelSpecularOnly")

TESSEM2
*******

TESSEM reads the following local values from ``surf_field``:

- ``"t"``: surface skin temperature [K];
- ``"wind speed"``: 10-m wind speed [m/s]; and
- ``"salinity"``: salinity [kg/kg].

Each value can use any normal :class:`~pyarts3.arts.SurfaceData`
representation, including a constant, a latitude/longitude field, or a
function.  Surface Jacobian targets for all three inputs are evaluated by
finite differences using the target perturbation.

TELSEM2
*******

TELSEM obtains its spatial variation from its monthly atlas.  It uses
``surf_field`` only for the local surface geometry and evaluates the atlas for
the ray point and local surface normal.

Surface-boundary behavior
*************************

Both models are polarized mirrors.  They emit what they do not reflect of the
radiation that ``spectral_rad_closed_surf_agenda`` gives.

The models give the vertical and horizontal reflectances but not the phase
between the two reflected amplitudes, which the U and V elements of the
reflection need.  ARTS assumes the phase of a loss-free surface below the
Brewster angle, as described in
:ref:`Sec Polarization reflectance without phase`.  The flat scalar
reflectance uses the same assumption.

