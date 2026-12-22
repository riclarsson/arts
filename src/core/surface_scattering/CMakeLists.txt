add_library(surface_scattering STATIC
    cox_munk.cc
    diffuse.cc
    hapke.cc
    lambertian.cc
    flat_scalar.cc
    fresnel.cc
    horizontal_surface.cc
    ross_li.cc
    rpv.cc
    specular.cc
    empirical.cc
    surface_parameter.cc
    surface_scattering_model.cc
)

target_include_directories(surface_scattering PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(surface_scattering PUBLIC matpack surface physics rtepack legendre)

