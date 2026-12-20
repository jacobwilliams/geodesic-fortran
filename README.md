
![geodesic-fortran](media/logo.png)
============

Implementation of geodesic routines in modern Fortran.

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![Docs](https://img.shields.io/badge/docs-API%20reference-blue.svg)](https://jacobwilliams.github.io/geodesic-fortran/)
[![GitHub release](https://img.shields.io/github/release/jacobwilliams/geodesic-fortran.svg?style=plastic)](https://github.com/jacobwilliams/geodesic-fortran/releases/latest)
[![Build Status](https://github.com/jacobwilliams/geodesic-fortran/actions/workflows/CI.yml/badge.svg)](https://github.com/jacobwilliams/geodesic-fortran/actions)
[![codecov](https://codecov.io/gh/jacobwilliams/geodesic-fortran/branch/master/graph/badge.svg?token=BHtd51oUTE)](https://codecov.io/gh/jacobwilliams/geodesic-fortran)

### Description

This is a library to solve geodesic problems on a planetary body (e.g., the Earth).

## Documentation

Some of the algorithms in this library:

| Procedure | Body Shape | Description | Reference |
| --- | --- | --- | --- |
| [cartesian_to_geodetic_triaxial](https://jacobwilliams.github.io/geodesic-fortran/proc/cartesian_to_geodetic_triaxial.html) | Triaxial | Cartesian to geodetic | [Karney](https://geographiclib.sourceforge.io/doc/triaxial.html), [Panou & Korakitis (2022)](https://link.springer.com/article/10.1007/s00190-022-01650-9) |
| [cartesian_to_geodetic_triaxial_2](https://jacobwilliams.github.io/geodesic-fortran/proc/cartesian_to_geodetic_triaxial_2.html) | Triaxial | Cartesian to geodetic | [Bektas (2015)](https://www.arcjournals.org/international-journal-of-mining-science/volume-1-issue-1/4) |
| [CartesianIntoGeodeticI](https://jacobwilliams.github.io/geodesic-fortran/proc/cartesianintogeodetici.html) | Triaxial | Cartesian to geodetic | [Diaz-Toca, Marin & Necula (2020)](https://www.sciencedirect.com/science/article/pii/S0098300420305410?via%3Dihub) |
| [CartesianIntoGeodeticII](https://jacobwilliams.github.io/geodesic-fortran/proc/cartesianintogeodeticii.html) | Triaxial | Cartesian to geodetic | [Diaz-Toca, Marin & Necula (2020)](https://www.sciencedirect.com/science/article/pii/S0098300420305410?via%3Dihub) |
| [heikkinen](https://jacobwilliams.github.io/geodesic-fortran/proc/heikkinen.html) | Biaxial | Cartesian to geodetic | Heikkinen (1982) |
| [olson](https://jacobwilliams.github.io/geodesic-fortran/proc/olson.html) | Biaxial | Cartesian to geodetic | [Olson (1996)](https://ieeexplore.ieee.org/document/481290) |
| [direct](https://jacobwilliams.github.io/geodesic-fortran/proc/direct.html) | Biaxial | Direct geodesic problem | [Karney (2013)](https://link.springer.com/article/10.1007/s00190-012-0578-z) |
| [direct_vincenty](https://jacobwilliams.github.io/geodesic-fortran/proc/direct_vincenty.html) | Biaxial | Direct geodesic problem | [Vincenty (1975)](https://www.ngs.noaa.gov/PUBS_LIB/inverse.pdf) |
| [inverse](https://jacobwilliams.github.io/geodesic-fortran/proc/inverse.html) | Biaxial | Inverse geodesic problem | [Karney (2013)](https://link.springer.com/article/10.1007/s00190-012-0578-z) |
| [inverse_vincenty](https://jacobwilliams.github.io/geodesic-fortran/proc/inverse_vincenty.html) | Biaxial | Inverse geodesic problem | [Vincenty (1975)](https://www.ngs.noaa.gov/PUBS_LIB/inverse.pdf) |
| [great_circle_distance](https://jacobwilliams.github.io/geodesic-fortran/proc/great_circle_distance.html) | Sphere | Great circle distance | [Vincenty (1975)](https://www.ngs.noaa.gov/PUBS_LIB/inverse.pdf) |


See the latest API documentation for the [full list](https://jacobwilliams.github.io/geodesic-fortran/). This was generated from the source code using [FORD](https://github.com/Fortran-FOSS-Programmers/ford) (i.e. by running `pixi run -e docs docs`).


## Compiling

A `fpm.toml` file is provided for compiling geodesic-fortran with the [Fortran Package Manager](https://github.com/fortran-lang/fpm). For example, to build:

```
fpm build --profile release
```

By default, the library is built with double precision (`real64`) real values. Explicitly specifying the real kind can be done using the following processor flags:

Preprocessor flag | Kind  | Number of bytes
----------------- | ----- | ---------------
`REAL32`  | `real(kind=real32)`  | 4
`REAL64`  | `real(kind=real64)`  | 8
`REAL128` | `real(kind=real128)` | 16

For example, to build a single precision version of the library, use:

```
fpm build --profile release --flag "-DREAL32"
```

For `direct`, `inverse`, and `area`, 6th order series expansions are used for `REAL32` and `REAL64`, and 20th order ones for `REAL128`. The error is close to roundoff for a flattening up to about 0.02 (`REAL64`) or 0.065 (`REAL128`), and is larger for flatter bodies (for a flattening of 0.1, it is about 1e-10 and 1e-28 of the body radius). The Vincenty methods are truncated series, and are not more accurate in `REAL128` than in `REAL64`.

To run the unit tests:

```
fpm test --profile release
```

To use `geodesic-fortran` within your fpm project, add the following to your `fpm.toml` file:
```toml
[dependencies]
geodesic-fortran = { git="https://github.com/jacobwilliams/geodesic-fortran.git" }
```

or, to use a specific version:
```toml
[dependencies]
geodesic-fortran = { git="https://github.com/jacobwilliams/geodesic-fortran.git", tag = "1.0.0"  }
```

### Development

The development tools (gfortran, fpm, FORD, and gcovr, from conda-forge) are managed with [pixi](https://pixi.sh). The CI runs the same tasks:

```
pixi run build                  # build the library (release)
pixi run test                   # run the tests (release)
pixi run test-debug             # run the tests with runtime checks and warnings turned on
pixi run -e docs docs           # build the API documentation with FORD into build/doc/
pixi run -e coverage coverage   # line coverage of src/ into build/coverage.xml
```

The coefficients of the `REAL128` series are generated by a script (which only requires Python). To change the order:

```
python3 tools/geodesic_series.py --update src/geodesic_module.F90 20
```

### License

This library is licensed under the permissive [BSD 3-Clause license](https://github.com/jacobwilliams/geodesic-fortran/blob/master/LICENSE.txt). It includes code derived from the following, which have their own licenses (see the same file):

* [geographiclib-fortran](https://github.com/geographiclib/geographiclib-fortran) and [geographiclib-octave](https://github.com/geographiclib/geographiclib-octave), by Charles Karney (MIT)
* The [C++ code](https://data.mendeley.com/datasets/s5f6sww86x/2) from Diaz-Toca, Marin & Necula (2020) (CC BY 4.0)

### References

* T. Vincenty, "[Direct and Inverse Solutions of Geodesics on the Ellipsoid with Application of Nested Equations](http://www.ngs.noaa.gov/PUBS_LIB/inverse.pdf)", Survey Review XXII. 176, April 1975.
* C. F. F. Karney,
  [Algorithms for geodesics](https://doi.org/10.1007/s00190-012-0578-z),
  J. Geodesy 87(1), 43–55 (2013);
  [Addenda](https://geographiclib.sourceforge.io/geod-addenda.html).
* C. F. F. Karney, "[Triaxial ellipsoids](https://geographiclib.sourceforge.io/doc/triaxial.html)", and the [GeographicLib Octave/MATLAB package](https://github.com/geographiclib/geographiclib-octave).
* G. Panou and R. Korakitis, "[Cartesian to geodetic coordinates conversion
  on an ellipsoid using the bisection method](https://link.springer.com/article/10.1007/s00190-022-01650-9)". Journal of Geodesy volume 96, Article number: 66 (2022).
* Gema Maria Diaz-Toca, Leandro Marin, Ioana Necula, "[Direct transformation from Cartesian into geodetic coordinates on a triaxial ellipsoid](https://www.sciencedirect.com/science/article/pii/S0098300420305410?via%3Dihub)", Computers & Geosciences, Volume 142, September 2020, 104551.

## Other links:

* `Geographiclib` [documentation](https://geographiclib.sourceforge.io/Fortran/doc) and [git repository](https://github.com/geographiclib/geographiclib-fortran)
* [Fortran Astrodynamics Toolkit](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit)
* FORWARD and INVERSE from the [NGS](http://www.ngs.noaa.gov/PC_PROD/Inv_Fwd/)

