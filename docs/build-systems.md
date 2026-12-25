# Build and installation

[First program](README.md#first-program) · [Core only](core.md#building-core) · [Shared libraries and Python](developer.md#calling-curupixa-from-python-and-other-languages)

## Install with CMake

Start in a Curupixa checkout with CMake 3.16 or newer and a C17 compiler. This POSIX example installs static libraries in a private prefix. Set `CMAKE_INSTALL_LIBDIR` explicitly so the pkg-config path below also works on systems that default to `lib64`.

```sh
prefix="$PWD/build/install"
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib
cmake --build build/release --parallel
(cd build/release && ctest --output-on-failure)
cmake --install build/release
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
```

To use the installation from a separate application, save the [first program](README.md#first-program) as `main.c` and put this `CMakeLists.txt` beside it.

```cmake
cmake_minimum_required(VERSION 3.16)
project(first_curupixa LANGUAGES C)
find_package(curupixa CONFIG REQUIRED)
add_executable(first_curupixa main.c)
# This target supplies the public headers and links the required components.
target_link_libraries(first_curupixa PRIVATE curupixa::phylogenetics)
```

In that directory, run `cmake -S . -B build -DCMAKE_PREFIX_PATH="$prefix"` and `cmake --build build`. On a single-configuration POSIX build run `./build/first_curupixa`. The prefix tells CMake where to find the installed package. For a shared build add `-DBUILD_SHARED_LIBS=ON` and make the installed libraries visible to your system loader. For a checkout embedded in an application, use [add_subdirectory](README.md#first-program).

| CMake target | pkg-config package |
| --- | --- |
| `curupixa::core` | `curupixa-core` |
| `curupixa::runtime` | `curupixa-runtime` |
| `curupixa::phylogenetics` | `curupixa-phylogenetics` |
| `curupixa::gene_species` | `curupixa-gene-species` |
| `curupixa::inference` | `curupixa-inference` |
| `curupixa::curupixa` | `curupixa` |

Use `pkg-config --cflags --libs --static curupixa-phylogenetics` for a static phylogenetics client or omit `--static` for shared linking. Both tools include the libraries required by the component you select.

Installed public headers live under `include/curupixa` in the prefix. The library directory contains `cmake/curupixa`, `pkgconfig` and the enabled archives or shared objects. The installed `curupixa.h` includes the enabled interfaces. [Library organisation](developer.md#library-organisation) gives the corresponding filenames.

## Choosing a build system

| Requirement | CMake | Autotools |
| --- | --- | --- |
| Fresh Git checkout | CMake and a C17 compiler. | Autoconf, Automake and Libtool generate the build scripts, then configure/make. |
| Embed a submodule | `add_subdirectory()` and a target that supplies include paths and libraries. | Recursive configuration or downstream Makefile integration with component libraries. |
| Installed developer use | Exported CMake config/target plus pkg-config. | pkg-config and normal installed library/headers. |
| Static/shared and Python extension linkage | Static libraries contain position-independent code by default. Set `BUILD_SHARED_LIBS=ON` for shared libraries. | Libtool builds static and shared libraries. Use `--with-pic` when an archive will enter a shared extension. |
| Conda, Galaxy dependency package or container prefix | Configure, build and install under a chosen prefix. Staging is supported. | Run configure, make and make install under a chosen prefix. Staging is supported. |
| Source-release archive | Compiler and CMake required by the documented workflow. | Distributed generated `configure` supports compiler/make without installing bootstrap tools. |
| Maintenance | Source/header/test lists and optional dependency switches. | Equivalent lists/switches plus generated-script bootstrap and distribution checks. |

For an Autotools build from a checkout, run `autoreconf -fi` once in the source directory. Then configure and install in a separate directory. A release archive with a generated `configure` script lets you start here directly.

```sh
# Start at the top of the source tree.
prefix="$PWD/build/install-auto"
mkdir -p build/auto
cd build/auto
../../configure --prefix="$prefix"
make -j4
make check
make install
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
```

For a general-purpose installation with Core alone, add `--disable-phylogenetics` to `configure` or use `-DCURUPIXA_BUILD_PHYLOGENETICS=OFF` in a fresh CMake build directory.

## Optional parallel execution

Configure with `-DCURUPIXA_ENABLE_OPENMP=ON` in CMake or `--enable-openmp` in Autotools to enable [parallel batches](parallelism.md). Both default to serial execution. A parallel build needs a compiler with OpenMP support and its matching runtime. The same headers and calls work with either build. `cmake --build ... --parallel` only controls compilation.

A shared Core library links directly to the OpenMP runtime. In a static build CMake supplies the OpenMP link flags to C and C++ consumers. With pkg-config use `--static` and a compatible compiler driver. Use the same OpenMP runtime throughout a process to let the library recognise an active outer region. The application controls MPI, affinity and thread limits.

For a known set of processors, `-DCURUPIXA_ENABLE_AVX2=ON` enables AVX2 vector instructions and fused multiply-add (FMA). Only deploy such binaries to processors that support both. Other processor requirements can be enabled with `CURUPIXA_ENABLE_SSE42` for SSE4.2 and `CURUPIXA_ENABLE_RDRAND` for hardware random numbers. The corresponding Autotools options are `--enable-avx2`, `--enable-sse` and `--enable-rdrnd`. Use the default build for distribution across different machines. The [compiler measurements](performance.md#compiler-experiments) include portable, AVX2/FMA and link-time optimised builds.

## Optional codecs

A codec reads or writes a particular compression format. Core provides [file streams](files.md) in every build. The default build reads and writes uncompressed files. Enable individual codecs with `CURUPIXA_ENABLE_ZLIB`, `CURUPIXA_ENABLE_BZIP2`, `CURUPIXA_ENABLE_LZMA` and `CURUPIXA_ENABLE_ZSTD` in CMake, or `--enable-zlib`, `--enable-bzip2`, `--enable-lzma` and `--enable-zstd` in Autotools. Install the selected development headers and libraries before configuring the build. Static consumers inherit the codec link requirements. Shared builds expose the stream interface and load the codec libraries at run time. pkg-config places codec requirements in `Libs.private`, used with `--static`.

## Verification

The continuous integration workflow builds static and shared libraries, runs functional tests, checks installed C17/C++17 headers and consumers, and builds core with Autotools. The [historical verification records](history.md#local-validation) give the tool versions and results for codec interoperability, source releases and sanitiser runs.

## Reproduce an Autotools release check

Run `autoreconf -fi` in a disposable source copy named `source`. Run the following commands in a separate build directory beside it.

```sh
../source/configure --prefix="$PWD/install" --enable-zlib --enable-bzip2 --enable-lzma
make -j4
make -j4 check
make install
make -j4 distcheck DISTCHECK_CONFIGURE_FLAGS='--enable-zlib --enable-bzip2 --enable-lzma'
```

The install prefix keeps the test installation inside the build directory.

## Primary references

- The CMake manual describes [subdirectory builds](https://cmake.org/cmake/help/latest/command/add_subdirectory.html) and [exported/relocatable package targets](https://cmake.org/cmake/help/latest/guide/importing-exporting/index.html).
- The GNU Automake manual explains the [distribution check workflow](https://www.gnu.org/software/automake/manual/html_node/Checking-the-Distribution.html).
