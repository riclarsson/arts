"""Tests for FlatScalarSurfaceScatterer.

Verifies:
1. Construction and attribute access.
2. Properties: brdf_matrix_specular is, at all angles, the isotropic mirror
   diag(R, R, -R, -R), which is also the reflectance of a Fresnel surface of the
   same power reflectance at normal incidence; the emissivity is its complement
   to I4; diffuse tensors are None.
3. Values of R outside [0, 1] are an error.
4. A homogeneous reflectivity over frequency, latitude and longitude in the
   spectral surface field equals a constant one of the surface field.
5. XML round-trip.
6. MapOfSurfaceScatteringModel accepts the type.
"""

import os
import tempfile

import numpy as np
import pyarts3 as pyarts

arts = pyarts.arts

# ---------------------------------------------------------------------------
# Common grids
# ---------------------------------------------------------------------------
f_grid  = arts.Vector([1e11, 2e11, 3e11])
za_inc  = arts.Vector([0.0, 30.0])
aa_inc  = arts.Vector([0.0])
za_scat = arts.Vector([0.0, 90.0])
aa_scat = arts.Vector([0.0])
surf_pt = arts.SurfacePoint()
surf_pt.normal = [180.0, 0.0]

r_uniform = 0.3
surf_pt["uniform"] = r_uniform

# Properties that depend on frequency
spectral = arts.SurfaceSpectralField()


def geodetic_field(freqs, lats, lons, data):
    """SpectralGeodeticField3 over (frequency [Hz], latitude [deg], longitude [deg])."""
    g = arts.SpectralGeodeticField3()
    g.grids = (arts.AscendingGrid(freqs), arts.LatGrid(lats), arts.LonGrid(lons))
    g.data = np.array(data, dtype=float).reshape(len(freqs), len(lats), len(lons))
    return g


# ---------------------------------------------------------------------------
# Test 1: Construction and attribute access
# ---------------------------------------------------------------------------
sc = arts.FlatScalarSurfaceScatterer("uniform")
assert sc.reflectivity == "uniform"
print("Test 1 passed: construction and attribute access")

# ---------------------------------------------------------------------------
# Test 2: Spectral BRDF / emissivity values
# ---------------------------------------------------------------------------
props = sc.get_surface_scattering_model_properties(
    surf_pt, spectral, 30.0, 45.0, f_grid, za_inc, aa_inc, za_scat, aa_scat)

brdf = np.array(props.brdf_matrix_specular)
emiss = np.array(props.emissivity_vector_specular)

assert brdf.shape == (len(f_grid), len(za_inc), len(aa_inc), len(za_scat), len(aa_scat), 4, 4)

# Diffuse tensors must be missing for the purely specular model
assert props.brdf_matrix_diffuse is None, "Diffuse BRDF must be None for the flat-scalar model"
assert props.emissivity_vector_diffuse is None, "Diffuse emissivity must be None for the flat-scalar model"

mirror = np.diag([1.0, 1.0, -1.0, -1.0]) * r_uniform

# Vertical and horizontal polarization are alike at normal incidence, where a
# dielectric has R = ((n - 1) / (n + 1))^2
n = (1.0 + np.sqrt(r_uniform)) / (1.0 - np.sqrt(r_uniform))
surf_pt["refractive index"] = n
r_fresnel = np.array(arts.FresnelSurfaceScatterer("refractive index").get_surface_scattering_model_properties(
    surf_pt, spectral, 30.0, 45.0, f_grid, arts.Vector([0.0]), aa_inc, arts.Vector([0.0]), aa_scat
).brdf_matrix_specular)[0, 0, 0, 0, 0]

assert np.allclose(mirror, r_fresnel, atol=1e-14), \
    f"A scalar reflectance is Fresnel reflection at normal incidence\n{mirror}\n!=\n{r_fresnel}"

for fi in range(len(f_grid)):
    # Specular BRDF: the same at all angles
    for zi in range(len(za_inc)):
        for ai in range(len(aa_inc)):
            for zs in range(len(za_scat)):
                for as_ in range(len(aa_scat)):
                    m = brdf[fi, zi, ai, zs, as_]
                    assert np.allclose(m, mirror, atol=1e-14), \
                        f"Specular BRDF differs from an isotropic mirror\n{m}\n!=\n{mirror}"
    # Specular emissivity: what is not reflected
    for zs in range(len(za_scat)):
        for as_ in range(len(aa_scat)):
            me = emiss[fi, zs, as_]
            assert np.allclose(me + mirror, np.eye(4), atol=1e-14), \
                f"Specular reflectance and emissivity must add to I4\n{me}\n+\n{mirror}"
print("Test 2 passed: flat-scalar BRDF/emissivity values")

# ---------------------------------------------------------------------------
# Test 3: A reflectivity outside [0, 1]
# ---------------------------------------------------------------------------
spectral["out of range"] = geodetic_field([1e10, 1e12], [0.0], [0.0], [-0.1, 1.1])
for model in (arts.FlatScalarSurfaceScatterer, arts.LambertianSurfaceScatterer):
    for freq in (1e10, 1e12):
        try:
            model("out of range").get_surface_scattering_model_properties(
                surf_pt, spectral, 0.0, 0.0, arts.Vector([freq]), za_inc, aa_inc, za_scat, aa_scat)
        except RuntimeError:
            continue
        raise AssertionError(f"{model.__name__} must refuse a reflectivity outside [0, 1]")
print("Test 3 passed: values outside [0, 1] are refused")

# ---------------------------------------------------------------------------
# Test 4: Homogeneous field reflectivity == constant reflectivity
# ---------------------------------------------------------------------------
field3 = geodetic_field([1e10, 1e12], [-90.0, 90.0], [-180.0, 179.0],
                        np.full((2, 2, 2), r_uniform))
spectral["uniform field"] = field3
scf = arts.FlatScalarSurfaceScatterer("uniform field")

props1 = sc.get_surface_scattering_model_properties(
    surf_pt, spectral, 30.0, 45.0, f_grid, za_inc, aa_inc, za_scat, aa_scat)
props_f = scf.get_surface_scattering_model_properties(
    surf_pt, spectral, 30.0, 45.0, f_grid, za_inc, aa_inc, za_scat, aa_scat)
assert np.allclose(np.array(props1.brdf_matrix_specular),
                   np.array(props_f.brdf_matrix_specular), atol=1e-12)
assert np.allclose(np.array(props1.emissivity_vector_specular),
                   np.array(props_f.emissivity_vector_specular), atol=1e-12)
print("Test 4 passed: homogeneous field equals constant reflectivity")

# ---------------------------------------------------------------------------
# Test 5: XML round-trip
# ---------------------------------------------------------------------------
with tempfile.NamedTemporaryFile(suffix=".xml", delete=False) as f:
    fname = f.name
try:
    scf.savexml(fname)
    sc_reload = arts.FlatScalarSurfaceScatterer()
    sc_reload.readxml(fname)
    assert sc_reload.reflectivity == scf.reflectivity
    props_r = sc_reload.get_surface_scattering_model_properties(
        surf_pt, spectral, 30.0, 45.0, f_grid, za_inc, aa_inc, za_scat, aa_scat)
    assert np.allclose(np.array(props_f.brdf_matrix_specular),
                       np.array(props_r.brdf_matrix_specular), atol=1e-12)
    print("Test 5 passed: XML round-trip")
finally:
    os.unlink(fname)

# ---------------------------------------------------------------------------
# Test 6: MapOfSurfaceScatteringModel accepts the type
# ---------------------------------------------------------------------------
mosm = arts.MapOfSurfaceScatteringModel()
mosm.add("flat_scalar", sc)
mosm.add("flat_scalar_field", scf)
assert "flat_scalar" in mosm and "flat_scalar_field" in mosm
bulk = mosm.get_surface_scattering_model_properties(
    surf_pt, spectral, 30.0, 45.0, f_grid, za_inc, aa_inc, za_scat, aa_scat)
brdf_bulk = np.array(bulk.brdf_matrix_specular)
assert not np.all(brdf_bulk == 0.0), "Bulk specular BRDF should be non-zero"
print("Test 6 passed: MapOfSurfaceScatteringModel accepts the type")

print("\nAll FlatScalarSurfaceScatterer tests passed.")
