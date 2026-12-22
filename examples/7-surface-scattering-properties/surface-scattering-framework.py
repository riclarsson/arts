#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May 20 10:44:35 2026

@author: u242031
"""
import numpy as np
import pyarts3.arts as paa3


freq=np.linspace(10e9,120e9,4)
refl_data=np.random.rand(len(freq))
refl1d=paa3.SpectralGeodeticField3(data=refl_data.reshape(-1,1,1), grids=(freq,[0.0],[0.0]))


lat=np.linspace(-90,90,3)
lon=np.linspace(-180,180,4,endpoint=False)
freq2d=np.linspace(10e9,100e9,5)
refl2d_data=np.random.rand(len(freq2d),len(lat),len(lon))
refl2d=paa3.SpectralGeodeticField3(data=refl2d_data, grids=(freq2d,lat,lon))


surf_spectral_field=paa3.SurfaceSpectralField()
surf_spectral_field['type1 reflectivity']=refl1d
surf_spectral_field['types2 reflectivity']=refl2d

Lambertian=paa3.LambertianSurfaceScatterer('type1 reflectivity')
LambertianField=paa3.LambertianSurfaceScatterer('types2 reflectivity')

surface_models=paa3.MapOfSurfaceScatteringModel()
surface_models.add('type1',Lambertian)
surface_models['types2']=LambertianField


print(surface_models)