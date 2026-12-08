# High-Aspect-Ratio T-Matrix Toolbox (HARTT): Loose file version
Whilst this work is under review for publication, it will be released under a AGPLv3.0 LICENSE (SEE LICENSE FILE).

## Getting started
HARTTloose is a package free repository of the HARTT functions. There is no installation for this software. This repository contains all of the needed files to produce the results showcased in:

* A. B. Stilgoe, T. A. Nieminen and H. Rubinsztein-Dunlop (2025). “Computational toolbox for scattering of focused light from flattened or elongated particles using spheroidal wavefunctions.” Journal of Quantitative Spectroscopy and Radiative Transfer, 331, 109267. https://doi.org/10.1016/j.jqsrt.2024.109267

To run an example, simply enter the ``examples`` directory and run one of the examples, it will automatically add any paths you need to successfully run the code.

Personally, I suggest that the ``testing\run_test.m`` m-file be run first to see if there are some problems. If it fails the first time, run it twice more to see if it passes. It can fail in the tests checking wavefuncitons with a numerical calculation of curl because of numerical instability near poles. This is a far-future improvement for the toolbox unless it is something you would wish to look at!

### Writing your own code
You will need to put:
```matlab
addpath ./harttloose ./harttloose/provided
```
at the start of your program to use the toolbox. If you wish you could simplify this by moving the ``provided`` directory contents into the ``harttloose`` directory.

## About the ``provided`` directory and other loose files...
This directory contains several functions that can be found in other packages such as [ott](https://github.com/ilent2/ott/), in cases where you wish to use those functions instead you can interchange them without issue.

There are a series of functions that I do not mention in this README. These functions are still part of the toolbox, but they are not an important feature of the toolbox. By talking about them further, I take away from the important functions I list in the section below.

## Summary of toolbox functions
All main toolbox functions come with some sort of help message that describes what goes in and comes out of them. For more details use the MATLAB command line: ``>> help <function name>``.
- There are 4 coordinate transforms:
  - ``xyz2xietaphi``
  - ``rtp2xietaphi``
  - ``xietaphi2xyz``
  - ``xietaphi2rtp``
- There are 4 vector-field transforms that also call their matching coordinate transform:
  - ``xyzv2xietaphiv``
  - ``rtpv2xietaphiv``
  - ``xietaphiv2xyzv``
  - ``xietaphiv2rtpv``
- Three base wave functions:
  - ``spheroidalS1`` - Angular spheroidal wavefunctions of the first kind.
  - ``spheroidalR1`` - Radial spheroidal wavefunctions of the first kind.
  - ``spheroidalR2`` - Radial spheroidal wavefunctions of the second kind.
- Two sets of vector wavefunctions:
  - ``spheroidalvwf`` - Outputs outgoing, incoming, and regular vector wavefunctions
  - ``spheroidalvwf_farfield`` - Outputs only outgoing and incoming vector wavefunctions that are accurate in double precision only for $c\xi>10^{7.5}$.
- sT-Matrix functions that all start with ``stmatrix``:
  - ``stmatrix_spheroid_ebcm``
  - ``stmatrix_spheroid_pm``
  - ``stmatrix_cylinder_ebcm``
  - ``stmatrix_cylinder_pm``
  - ``stmatrix_surface_ebcm`` - EBCM for any axisymmetric surface given as quadrature points on its profile. For concave shapes such as the red blood cell, the optional ``sources`` argument adds outgoing internal-field sources on the axis outside the particle (in the dimples), which makes EBCM converge where it otherwise diverges.
  - ``stmatrix_surface_pm`` - Least-squares point matching of the surface fields, with scaled columns, for the same surface input. It converges for concave shapes where EBCM stalls, but it needs larger nmax. ``examples/example_rbc.m`` notes it as an alternative for the ADDA red blood cell shape.
- Beam shape coefficient generators that start with ``bsc`` and end with ``spheroidal``:
  - ``bsc_plane_spheroidal``
  - ``bsc_bessel_spheroidal``
- Mode transformation functions:
  - ``spheroidal_eigenpair`` - Computes one real-parameter separation eigenvalue and its normalized Legendre coefficients with MATLAB's Symbolic Math Toolbox. For example, `[lambda,u,degrees] = spheroidal_eigenpair(true,240,12,200,50)` requests 50 decimal digits. Pass an exact symbolic expression for `c` when its value is known beyond double precision. The single-mode field routines accept the same precision as a final argument, for example `spheroidalS1(true,240,12,200,0.375,false,50)` or `spheroidalR1(true,240,12,200,1.5,false,'natural',50)`. They round the refined coefficients to double before evaluating the fields.
  - ``spheroidal_u_coefficients`` - The fundamental routine that allows the toolbox to function. It is responsible for solving the spheroidal eigenvalue problem and generating the basis weights.
  - ``spheroidal_expansion`` - Generates the vector mode transformation between spherical-and-spheroidal wavefunctions.
  - ``spherical_to_spheroidal`` - Enables *ott* T-matrix and beam shape coefficients (the data) to be converted to spheroidal coefficients.
  - ``spheroidal_to_spherical`` - Transforms sT-matrix and spheroidal beam shape coefficients into spherical mode data for import into *ott*.
- Other `main' functions:
  - ``aspect_ratio_to_conk`` - Estimates the interfocal radius needed for an expansion in spheroidal wavefunctions.
  - ``change_nmax_spheroidal``
  - ``mode_couplings_spheroidal`` - For sT-matrix that use rotational and mirror symmetry reduction
  - ``ndotxietaphicross`` - For EBCM
  - ``neg_spheroidal_continued_fractions`` - used by ``spheroidal_u_coefficients``
  - ``spheroidal_continued_fractions`` - used by ``spheroidal_u_coefficients``
  - ``spheroidal_scale_factors`` - (pretty optional though is used somewhere).
