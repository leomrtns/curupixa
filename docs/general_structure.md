# Source and installed files

## Repository layout
`include/curupixa/` contains installed public headers. The component umbrellas include their public prerequisites and expose the individual declarations; applications may use one umbrella instead of learning every header. `src/` contains their implementations and private headers. `src/global/` contains context, logging, random-number and hash support; the directory name is historical and does not require process-global application state. Private synchronisation and constants stay outside the installed API.

`tests/test_*.c` contains the regression suites. `examples/` demonstrates public API use, and `docs/` contains these guides.
## Build files
Keep generated files below `build/`. CMake places configuration headers and package metadata inside the selected build directory, so different build configurations can coexist.

See [Build-system decision](build-systems.md) for the CMake and Autotools workflows.
## Installed files
An installation places public headers in `${prefix}/include/curupixa` and the library in `${prefix}/${CMAKE_INSTALL_LIBDIR}`. The library directory is usually `lib`, but packaging toolchains can select another location.

Static builds produce `libcurupixa_core.a`, `libcurupixa_runtime.a`, `libcurupixa_phylogenetics.a`, `libcurupixa_gene_species.a` and `libcurupixa_inference.a` for enabled components. Shared builds use the corresponding platform-specific shared-library names. See [Library organisation](library-architecture.md) for component dependencies and optional builds. CMake package configuration is installed below the library directory's `cmake/curupixa` folder; pkg-config metadata is installed as `pkgconfig/curupixa.pc`.
## Using the API
CMake consumers link `curupixa::curupixa`, either through `add_subdirectory()` or `find_package(curupixa CONFIG REQUIRED)`. This target supplies the include paths and link requirements.

Include `<curupixa/curupixa.h>` for every public interface enabled in the installation. Both CMake and Autotools generate the installed umbrella for the selected components, so it also works in a numerical-only installation. `<curupixa/inference.h>`, `<curupixa/gene_species.h>`, `<curupixa/phylogenetics.h>` and `<curupixa/core.h>` collect the named component and its public prerequisites. Individual object headers remain available for narrower includes. The [header reference](header-reference.md) lists all public declarations; the [dependency diagrams](dependencies.md) show every maintained C/H file.

Objects expose read-only views with documented lifetimes and return recoverable statuses. See [Migration coverage](migration.md) for the relationship between biomcmc-lib and the redesigned interfaces.
