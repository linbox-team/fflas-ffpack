# FFLAS-FFPACK: Finite Field Linear Algebra Subroutines/Package

CI Inria: [![Build Status](https://ci.inria.fr/linbox/buildStatus/icon?job=FFLAS-FFPACK)](https://ci.inria.fr/linbox/view/LinBox%20ecosystem/job/FFLAS-FFPACK/)

## PURPOSE

The FFLAS-FFPACK library provides a set of basic routines for linear algebra over a finite field or the ring of integers with dense and sparse matrices.

It is inspired by the BLAS interface (Basic Linear Algebra Subprograms) and the LAPACK library for numerical linear algebra, and shares part of their design. Yet it differs in many aspects due to the specifities of computing over exact domains such as a finite fields and the field of rationals:
- it is generic with respect to the finite field, so as to accomodate a large variety of field sizes and implementations;
- consequently all routines use the C++ template genericity and the library is primarily meant to be used as a source code library, to be included and compiled in the user's software.
- However, we also provide a compiled version instantiating most common routines over the most common finite fields.

## LICENSE

FFLAS-FFPACK is distributed unded the terms of the GNU LGPL v2.1 or later (see COPYING.LESSER).

## REQUIREMENTS:
- a C++ compiler supporting C++11 standard. More precisely g++ v5 or greater, clang++ v3.4 or greater, icpc v16 or greater (earlier versions of clang and icpc might also work but have not been tested)
- A BLAS library conforming to either the C or Fortran BLAS standard: OpenBLAS (recommended), or ATLAS. Make sure to use a single threaded version of the BLAS library.
- [Givaro](https://github.com/linbox-team/givaro) version at least 4.1.2, providing the implementations of the coefficient fields/rings.

## INSTALLATION

### In brief:
- if you are compiling a released tar.gz archive, use ```./configure <options> && make && make install```
- if you are compiling the upstream git master branch, juste replace `configure` by `autogen.sh` in the above command: the configure script will be auto-generated and run with the arguments passed to `autogen.sh`

### Most commonly used options
- `--with-blas-libs=<libs>` : to specify the arguments for the linker to find the BLAS
- `--enable-precompilation` : to precompile the standard templates specializations (and gain some compilation time later on)
- `--enable-metal` : on an Apple-silicon Mac, to share the single precision matrix products with the GPU (see below)
- `--enable-sme` : to use Arm SME kernels for the additions of float and double vectors (see below)

Type `./configure --help` to list all options available.
Note that `givaro` is automatically detected by pkg-config, so you no longer need to pass a `--with-givaro=...` option.
You may need to set the `PKG_CONFIG_PATH` environment variable to `<givaro-prefix>/lib/pkgconfig` if you have installed it in a non standard directory.

For example on a x86_64 architecture:
- Using OpenBLAS in Fedora:
   - install the package `openblas-devel.x86_64`,
   - run `./configure --with-blas-libs="-lopenblas"`
- Using OpenBLAS in Debian, Ubuntu, Mint, and all debian based distribution:
   - avoid using the distribution's package, as it is threaded by default. You need to
   compile openblas yourself on these systems,
   - run `./configure --with-blas-libs="-L/pathtolocalopenblas/lib -lopenblas" --with-blas-cflags="-I/pathtolocalopenblas/include"`
- Using ATLAS in Debian, Ubuntu, Mint:
   - install the package `libatlas-dev`,
   - run `./configure --with-blas-libs="-latlas -lcblas"`
- Using ATLAS in Fedora:
   - install the package `atlas-devel.x86_64`,
   - run `./configure --with-blas-libs="-L/usr/lib64/atlas -lsatlas"`.
- Using Accelerate Framework on OS-X:
   - run `./configure --with-blas-libs="-framework Accelerate"`.
- Using BLIS
   - Configure BLIS with, say, `./configure --enable-cblas auto`.
   - run fflas/ffpack's `./configure --with-blas-libs="-lblis -lpthread"`.


Then, simply run `make; make autotune; make install; make check`
Note that running the `autotune` target is optional but recommended as it will tune up the thresholds of various algorithms to your specific target host.
`make check` is also optional but recommended as a sanity check.

see INSTALL for further details.

### Apple silicon: the GPU and SME

Two options, both off by default, for Macs with Apple silicon (they change nothing on other machines):

- `--enable-metal` shares every large single precision matrix product between the GPU (Metal Performance Shaders)
  and the BLAS: the product is cut into strips of rows, the GPU takes strips from one end and the BLAS from the
  other, and on unified memory nothing is copied. It applies wherever `fgemm` ends in a single precision product
  (`Modular<float>`, `ModularBalanced<float>`, `ZRing<float>` and the fields converted to them); Metal has no double
  precision. It builds one small static library, `libfflas_metal.a`, that programs must link together with the
  Foundation, Metal and MetalPerformanceShaders frameworks: `fflas-ffpack-config --libs` and the pkg-config file
  list them. At run time, `FFLAS_METAL=0` switches it off and `FFLAS_METAL_MIN` sets the smallest dimension
  shared (default 2000). See `fflas-ffpack/fflas/fflas_metal/fflas_metal.h`.
- `--enable-sme` uses streaming SVE (the vector mode of Arm's Scalable Matrix Extension) for the additions and
  subtractions of float and double vectors that are aligned whole vectors, as in the Winograd recursion. It is
  header-only and checks for SME at run time; `FFLAS_SME=0` switches it off. See
  `fflas-ffpack/fflas/fflas_sme/fflas_sme.h`. (The matrix products already run on the SME units when the BLAS is
  Accelerate.)

Without either option, two changes to the additions (`fadd`, `fsub`, `faddin`, `fsubin`) apply:

- on any machine where the SIMD layer has no kernels (no SSE4.1, as on Arm), a unit-stride addition over a
  domain without reduction, such as the Winograd recursion's, is a loop that the compiler vectorises (NEON on
  Arm) instead of an element-by-element loop over strides;
- on Apple platforms, a matrix addition of at least 1 MB splits its rows over the performance cores (Grand
  Central Dispatch): the recursion runs its additions between the products, while the BLAS's threads are idle.
  `FFLAS_ADD_THREADS=T` sets the number of threads, and `FFLAS_ADD_THREADS=1` switches it off. Inside an OpenMP
  parallel region the rows are done in order, as before.

With Accelerate, whose BLAS is multi-threaded on its own, run `./configure --with-blas-libs="-framework Accelerate"
--enable-metal --enable-sme`.

### Homebrew install on Mac OSX

Homebrew bottles for fflas-ffpack and givaro are made available by Macaulay2's [tap](https://github.com/Macaulay2/homebrew-tap). You can install them with the following steps:
```
brew tap Macaulay2/tap
brew install givaro
brew install fflas-ffpack
```

## KNOWN BUGS


## AVAILABILITY

 from [linbox-team/fflas-ffpack](https://github.com/linbox-team/fflas-ffpack)

## AUTHORS

The FFLAS-FFPACK group (see AUTHORS file for a list of contributors).

## Citing FFLAS-FFPACK

If your research depends on the FFLAS-FFPACK library, please consider citing the project as

```
@manual{fflas-ffpack,
title = {{FFLAS-FFPACK}: {F}inite {F}ield {L}inear {A}lgebra {S}ubroutines / {P}ackage},
author = {The FFLAS-FFPACK group},
edition = {v2.4.1},
year = {2019},
note = {\url{http://github.com/linbox-team/fflas-ffpack}}
}
```

Or you may also consider citing the related research article:
```
@article{DGP:2008,
author = {Jean-Guillaume Dumas and Pascal Giorgi and Cl{\'e}ment Pernet},
title = {Dense Linear Algebra over Word-Size Prime Fields: the FFLAS and FFPACK Packages},
journal = {ACM Trans. on Mathematical Software (TOMS)},
volume = {35},
number = {3},
year = {2008},
issn = {0098-3500},
pages = {1--42},
doi = {10.1145/1391989.1391992},
publisher = {ACM Press},
address = {New York, NY, USA}
}
```

## Contact and discussion

For any bug report, feature or help request, please file an issue on github's [issue tracker](https://github.com/linbox-team/fflas-ffpack/issues).

Please address any other request, suggestion and comment to the discussion group [ffpack-devel](http://groups.google.com/group/ffpack-devel).
