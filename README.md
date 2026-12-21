![TU Delft Astrodynamics Toolbox (Tudat)](docs/_static/cover_github_grey_small.png)

The **TU Delft Astrodynamics Toolbox (Tudat)** is a powerful set of libraries that support astrodynamics and space research.
It can be used for a wide variety of purposes, ranging from the simulation studies of [reentry dynamics](https://docs.tudat.space/en/latest/examples/tudatpy-examples/propagation/reentry_trajectory.html) to the processing of [real tracking data of interplanetary missions](https://docs.tudat.space/en/latest/examples/tudatpy-examples/estimation/grail_odf_estimation.html).
The core functionality of Tudat is implemented in C++ and exposed to Python in the ``tudatpy`` package.
For a comprehensive overview of functionality and example applications, see our [user guide](https://docs.tudat.space/en/latest/) and the [API documentation](https://py.api.tudat.space/en/latest/).

To get started with Tudat, we recommend the installation of the ``tudatpy`` conda package, described on the [Installation page](https://docs.tudat.space/en/latest/getting-started/installation.html) of our user guide.
After that, take a look at our [quickstart guide](https://docs.tudat.space/en/latest/getting-started/quickstart.html) to set up your first orbit simulation with Tudat.
For complete example applications see our [examples page](https://docs.tudat.space/en/latest/index-examples.html) or the corresponding [tudatpy-examples](https://github.com/tudat-team/tudatpy-examples) repository.

> [!TIP]
> If you run into any issues while setting up your Tudat installation or simulations, please do not hesitate to contact us through our [Github discussions](https://github.com/orgs/tudat-team/discussions?discussions_q=) forum.

## Table of Contents

- [Structure of the `tudatpy` Repository](#structure-of-the-tudatpy-repository)
- [Compile `tudatpy` from Source](#compile-tudatpy-from-source)
  - [Prerequisites](#prerequisites)
  - [Compilation Steps](#compilation-steps)
  - [Verify your Build](#verify-your-build)
  - [Build options](#build-options)
  - [Optional: OpenMP Support](#optional-openmp-support)
  - [Optional: Mars Climate Database Interface](#optional-mars-climate-database-interface)
- [Contributing](#contributing)
- [Citation](#citation)

## Structure of the `tudatpy` Repository

This repository contains both the source code and the binding code, together with the respective documentation and examples folders.
The `src/tudatpy` directory mirrors the `tudatpy` module structure, which holds the C++ binding code and Python source code, alongside the docstrings of all package functionality.
The C++ source code is stored in the `include/tudat` and `src/tudat` directories.
The `.rst` files to build the API documentation are located in `docs/tudatpy`.

## Compile `tudatpy` from Source

### Prerequisites

- ``conda``: You must have ``conda`` installed on your system to obtain all required dependencies. See our [user guide](https://docs.tudat.space/en/latest/getting-started/use-of-tools/conda.html) for an introduction.
- **Windows Users**: While local builds on Windows are possible, note that support from the core developer team is limited.
  - Install [Visual Studio 2022, Version 17](https://learn.microsoft.com/en-us/visualstudio/releases/2022/release-history#evergreen-bootstrappers)
  - As an alternative, Windows Subsystem for Linux ([WSL](https://docs.microsoft.com/en-us/windows/wsl/install), see also our [user guide](https://docs.tudat.space/en/latest/getting-started/use-of-tools/windows-subsystem-for-linux.html)) can be installed for a Linux environment inside Windows.

### Compilation Steps

1. Clone the repository and enter directory

````
git clone https://github.com/tudat-team/tudatpy
cd tudatpy
````

2. Clone the `examples/tudatpy` submodule:

````
git submodule update --init --recursive
````

3. (optionally): Switch `tudatpy` to a new or an already existing branch using:

````
git checkout <branch-name>
````

We use the `develop` branch as default branch, which is updated frequently and used to build the weekly conda development version packages.
To build the latest stable version, use the `master` branch.

4. Retrieve dependencies

Create a conda environment from the provided `environment.yaml` file to retrieve all required dependencies, then activate it:

```
conda env create -f environment.yaml
conda activate tudatpy-dev
```

5. Install `pre-commit` hooks

This repository uses [pre-commit hooks](https://pre-commit.com) to automatically apply consistent formatting to all C++ and Python files.

Run 

```
pre-commit install
```

to install the pre-commit hooks.
After this, anything you commit will be automatically formatted using `clang-format` and `black`, without requiring your attention.

6. Build TudatPy

```
python build.py -h                    # Show help and available flags
python build.py -j <number-of-cores>  # Compile Tudatpy
python build.py --docs                # Compile Tudatpy and build API docs
```

This script compiles `tudatpy`. It will take some time to execute, but you can speed up the process by increasing the number of parallel threads used with the `-j` flag.
For instance, `-j 8` compiles with 8 parallel threads. Assume about 3 GB of RAM per thread: your computer may become unresponsive if the build needs more RAM than is available.
Once the project is built, all the build output is by default put into a directory called `build`, which is not tracked by Git.
You can add the `--docs` flag to build the API documentation, which will be saved inside the build directory.
The default build settings are optimized for a single build of the tudatpy kernel from scratch.
For settings that are better suited for development and frequent recompilation, see [Build options](#build-options).

> **Note**\
> The standard build also generates stubs for some kernels, that needs some additional data resources which can only be downloaded (step 8) after you have installed `tudatpy` *once* before.  So if this is the first time you are installing `tudatpy`, instead of the standard build, please do build without stubs like this:
> ```
> python build.py --skip-stubs -j4
> ```
> You can generate the stubs later after you have downloaded the resources.

7. Install

The `install.py` script installs `tudatpy` in your active conda environment.
When using editable mode (appending the `-e` flag) the Python files in the environment are linked the tudatpy source using symbolic links.
File modifications therefore affect the installed package immediately, while the compiled kernel remains the one in the selected build directory.

> [!WARNING]
> When using editable mode the Python files in your environment track the current state of your `tudatpy` source repository.
> The Python environment is therefore not guaranteed to be stable.
> Use editable mode only for active development and keep the checkout on a compatible revision.

Run `python install.py` without `-e` when the environment must remain independent of later source edits or branch switches. This installs a snapshot of the current build through CMake. Unlike editable installations, regular installations are not tracked by `uninstall.py` and must currently be removed manually.

> [!NOTE]
> If you are using Windows, you might have to run the following commands from a shell with admin privileges, since it modifies files inside your conda environment.

```
python install.py -h                 # Show help and available flags
python install.py -e                 # Editable development installation
python install.py                    # Frozen installation of the current build
```


8. Download resource files

To run simulations, or the test suite, you also need to download the standard set of resource files.  This includes ephemerides, gravity field, atmosphere models, etc. You can achieve this using the `tudatpy.resource_installer` module.  By default they are downloaded into `~/.tudat/resource`. First refresh the resource catalog, then download everything that is missing:

```shell
python -m tudatpy.resource_installer --mode manifest
python -m tudatpy.resource_installer --mode missing
```

Note that the additional resources takeup about 2 GB of disk space.  So if you want to download them to an alternate location for your convenience, you may do so with ``--dest`` (or by setting the ``TUDATPY_RESOURCE_DIR`` environment variable):

```shell
python -m tudatpy.resource_installer --mode missing --dest /path/to/resources
```

> **Note**\
> If this was the first time you are installing `tudatpy`, then you should have done the build step with the `--skip-stubs` flag. You can now generate the stubs that were skipped by running:
> ```
> python build.py --stubs-only
> ```

9. Uninstall

This script will remove tudatpy from your conda environment, but it will not delete the build directory.

```
python uninstall.py -h                # Show help and available flags
python uninstall.py                   # Uninstall Tudatpy
```

### Verify your Build

#### Running `tudatpy` tests

Within the `tudatpy` directory, run `pytest`  (packaged with CMake)

````
pytest
````
Use `pytest --no-remote-data` to skip tests that require a network connection.

Desired result:
````
=========================================== 6 passed in 1.78s ============================================
````

#### Running `tudat` tests

Note that `tudat` tests are only built when using the `--tests` flag with `build.py`, for example `python build.py --tests -j4`.

Enter the `tudatpy/build` directory and run the tests using `ctest`

````
cd build
ctest -j <number-of-cores>
````

Desired result:
````
..
100% tests passed, 0 tests failed out of 224
Total Test time (real) = 490.77 sec
````

Note that when running tests in parallel with `-j`, CTest may execute tests in a non-sequential order to minimize total execution time.

### Build options

Running `build.py` without options assumes that you are compiling `tudatpy` from scratch, with the goal of running Python scripts.
When you change the C++ code of Tudat or `tudatpy` and recompile frequently, other settings reduce the recompilation time.
By default, `build.py` uses a unity build: CMake merges several source files into one file and compiles them together. This makes a build from scratch faster, but a change to one source file recompiles all source files merged with it.
`build.py` runs the CMake configuration on every call, so the options of the latest call apply to the build directory.
`python build.py -h` lists all options; the main ones are:

- `-j <n>`: compile with `n` parallel threads (default: 1). Most source files need less than 2 GB of RAM to compile, the largest ones up to 3.5 GB (4.5 GB for Debug builds).
  Building the kernel with `-j 8` used up to 17 GB of RAM in our tests.
- `--no-unity-build`: switch off the unity build for the Tudat libraries (faster recompilation after changing a source file, slower build from scratch).
- `--reduced-optimization`: compile with `-O1` instead of `-O3` (faster compilation, slightly slower runtime).
- `--development-compiler-settings`: shorthand for `--no-unity-build --reduced-optimization`. Use this when you change the C++ code and recompile frequently.
- `--tests`: also build the Tudat C++ unit tests (see [Running `tudat` tests](#running-tudat-tests)).
- `--targets <target> ...`: build only the given CMake targets, without stubs and API documentation. For instance `--targets kernel` for the `tudatpy` kernel, or `--targets test_<directory>_<name>` for a single unit test (`unitTest<name>.cpp` in `tests/test_tudat/src/.../<directory>`).
- `--build-dir <dir>`: use `<dir>` instead of `build` as build directory. Changing `--no-unity-build`, `--reduced-optimization`, `--development-compiler-settings` or `--build-type` recompiles everything, so use a separate build directory for each combination you use.
- `--build-type Debug`: compile with debug symbols, for use with a debugger. Compared to the default `Release` build, this needs about 30 % more RAM per thread, linking the kernel takes about 30 s longer, and the compiled code runs about 2 times slower (with `--reduced-optimization`, Debug builds use `-O1` instead of `-Og`).
- `--skip-kernel`: do not build the `tudatpy` kernel, its stubs and the API documentation; use it with `--tests` when you only work on Tudat and its unit tests.
- `--clean`: remove the build directory before building.
- `--docs`: also build the API documentation, in `<build-dir>/api-docs`.
- `--skip-stubs`: do not generate the Python stubs (`.pyi` files in `<build-dir>/tudatpy-stubs`), which give code completion and type hints for `tudatpy` in IDEs. This saves time when you rebuild the kernel frequently.
- `--stubs-only`: only generate the stubs (and the API documentation with `--docs`) for an existing build, without running CMake and without compiling.

For example, when developing:

```
python build.py --development-compiler-settings --build-dir build-dev --targets kernel -j <n>
python build.py --development-compiler-settings --build-dir build-dev --tests --targets test_<directory>_<name> -j <n>
```

### Optional: OpenMP Support

To enable OpenMP, configure and build in a separate directory after activating
the build environment:

```bash
cmake -S . -B build-openmp -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
  -DCMAKE_INSTALL_PREFIX="$CONDA_PREFIX" -DCMAKE_BUILD_TYPE=Release \
  -DBoost_NO_BOOST_CMAKE=ON -DTUDAT_BUILD_WITH_OPENMP=ON
cmake --build build-openmp --parallel 1
python install.py --build-dir build-openmp
```

OpenMP defaults to `OFF`. CMake requires an OpenMP-capable C++ compiler and
runtime when this option is enabled.

To check whether the installed Python package was built with OpenMP:

```python
import tudatpy

print(tudatpy.is_openmp_available())
```

With OpenMP enabled, importing TudatPy sets `GOMP_SPINCOUNT=30000` if neither
`GOMP_SPINCOUNT` nor `OMP_WAIT_POLICY` is already set. This GNU libgomp setting
reduces wake-up overhead between short parallel loops and applies throughout
the process. Set either variable before launching Python to choose your own
wait policy. If another package has already initialized libgomp, the import
default may have no effect. Gravity models still use one thread by default.

### Optional: Mars Climate Database Interface

Tudat contains an interface to the [Mars Climate Database (MCD)](https://www-mars.lmd.jussieu.fr/MCD_pro/mcd_pro.html), which provides the [`mars_climate_database_climate_model`](https://py.api.tudat.space/en/latest/dynamics/environment_setup/atmosphere.html#tudatpy.dynamics.environment_setup.atmosphere.mars_climate_database_climate_model) and [`mars_climate_database_atmosphere_model`](https://py.api.tudat.space/en/latest/dynamics/environment_setup/atmosphere.html#tudatpy.dynamics.environment_setup.atmosphere.mars_climate_database_atmosphere_model) functions in `tudatpy.dynamics.environment_setup.atmosphere`.
This interface is not included in the default build or in the conda packages.
These two functions only exist in `tudatpy` (and are only listed in the API documentation) when Tudat is built with the MCD interface active, as described below.

> [!IMPORTANT]
> The MCD code and data are **not** distributed with Tudat, and are not open source.
> You must obtain the MCD (Fortran code and data files) yourself from the Laboratoire de Météorologie Dynamique, through the [MCD website](https://www-mars.lmd.jussieu.fr/MCD_pro/mcd_pro.html), before you can build Tudat with this interface.

To build Tudat with the MCD interface:

1. Place the MCD files in the `third_parties/mcd` directory of this repository (these paths are ignored by Git, so the MCD files will not be committed):

   ```
   third_parties/mcd/
   ├── CMakeLists.txt                      # Provided by Tudat
   ├── MCD.F90                             # MCD Fortran source (module `mcd`, with subroutine `call_mcd`)
   ├── interfaces/c_interfaces/mcd.h       # MCD C interface header
   └── data/                               # MCD data files
   ```

2. Install a Fortran compiler and the NetCDF libraries required by the MCD in your `tudatpy-dev` environment:

   ```
   conda install -c conda-forge gfortran netcdf-fortran
   ```

3. Build with the `--with-mcd` flag (which sets the CMake option `TUDAT_BUILD_WITH_MCD_INTERFACE=ON` and uses the `gfortran` compiler of your conda environment):

   ```
   python build.py --with-mcd -j <number-of-cores>
   ```

The absolute path of `third_parties/mcd/data` is stored in the compiled library as the default location of the MCD data files.
If you move the data files after compiling, provide their location through the `mcd_data_path` argument of [`mars_climate_database_climate_model`](https://py.api.tudat.space/en/latest/dynamics/environment_setup/atmosphere.html#tudatpy.dynamics.environment_setup.atmosphere.mars_climate_database_climate_model).

## Contributing

We are open to and appreciate external contributions!
Please take a look at our [contribution guidelines](https://github.com/tudat-team/tudatpy?tab=contributing-ov-file) for more information.


## Citation

If you use Tudat in your research, we appreciate a citation!
While we are preparing a journal publication, please use the following paper to cite the project in general:

```bibtex
@inproceedings{dirkx2022OpensourceAstrodynamicsTudatpy,
  title = {The Open-Source Astrodynamics {{Tudatpy}} Software – Overview for Planetary Mission Design and Science Analysis},
  booktitle = {{{EPSC}}},
  author = {Dirkx, Dominic and Fayolle, Marie and Garrett, Geoffrey and Avillez, Miguel and Cowan, Kevin and Cowan, Sean and Encarnacao, Joao and Fortuny Lombrana, Carlos and Gaffarel, Jérémie and Hener, Jonas and Hu, Xuanyu and Van Nistelrooij, Maarten and Oggionni, Filippo and Plumaris, Michael},
  date = {2022},
  doi = {10.5194/epsc2022-253},
  url = {https://meetingorganizer.copernicus.org/EPSC2022/EPSC2022-253.html},
}
```

To reference the orbit estimation capabilities of Tudat, use the following paper:

```bibtex
@inproceedings{gisolfi2025OpenSourceHighFidelityOrbit,
  title = {Open-{{Source High-Fidelity Orbit Estimation}} for {{Planetary Science}} and {{Space Situational Awareness Using}} the {{Tudat Software}}},
  booktitle = {{{IAF Astrodynamics Symposium}}},
  author = {Gisolfi, Luigi and Dirkx, Dominic and Avillez, Miguel and Dijkstra, Tristan and Fayolle, Sam and Filice, Valerio and Hener, Jonas and Minervino Amodio, Andrea and Sanchez Rodriguez, Alfonso and López Rivera, Antonio and Dahmani, Fabien and Garrett, Geoffrey and Cowan, Kevin and Hinüber, Lars and Kimon Plumaris, Michael and Reichel, Markus and Van Hulle, Simon and Alkahal, Riva and Cimò, Giuseppe and Encarnacao, Joao and Jeanjean, Marceau and Langbroek, Marco and Søndergaard, Martin and Molera Calves, Guifre and Root, Bart and Gehly, Steve and Hu, Xuanyu and Witte, Daan and Verdoes Kleijn, Gijs and Williams, Rees and Stiller, Dominik},
  date = {2025},
  pages = {1136--1155},
  publisher = {International Astronautical Federation (IAF)},
  location = {Sydney, Australia},
  doi = {10.52202/083087-0100},
  url = {http://www.proceedings.com/083087-0100.html},
  eventtitle = {{{IAC}}},
  isbn = {979-8-3313-2935-8}
}
```
