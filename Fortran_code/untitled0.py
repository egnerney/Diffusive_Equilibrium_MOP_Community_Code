#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Aug 21 16:33:35 2025

@author: edne8319
"""


import numpy as np

# Convert 1D arrays
for name in ['s', 'x', 'y', 'z', 'rho', 'r', 'lat', 'wlong', 'B']:
    arr = np.load(f'{name}.npy')
    np.savetxt(f'{name}.csv', arr, delimiter=',', fmt='%.15e')

# Convert 2D arrays preserving structure
for name in ['n0', 'T0', 'kappa0', 'kappa_temps_0']:
    arr = np.load(f'{name}.npy')  # Shape: (601, 10)
    np.savetxt(f'{name}.csv', arr, delimiter=',', fmt='%.15e')
    print(f"{name}: shape {arr.shape}")