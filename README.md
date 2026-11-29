<p align="center">
  <img src="docs/figures/banner.svg" width="760" alt="A vacancy jumps through a close-packed layer of Al, Mg and Zn atoms.">
</p>

<h1 align="center">LatticeMC</h1>

<p align="center">
  <b>Lattice Monte Carlo simulations of substitutional fcc alloys</b><br>
  kinetic Monte Carlo · canonical Monte Carlo · simulated annealing · cluster analysis
</p>

<p align="center">
  <a href="https://github.com/zhucongx/LatticeMonteCarlo/actions/workflows/cmake.yml"><img src="https://github.com/zhucongx/LatticeMonteCarlo/actions/workflows/cmake.yml/badge.svg?branch=main" alt="CMake"></a>
  <img src="https://img.shields.io/badge/C%2B%2B-20-3F78B5" alt="C++20">
  <img src="https://img.shields.io/badge/parallel-MPI%20and%20OpenMP-DE8D3A" alt="Parallel: MPI and OpenMP">
  <a href="docs/README.md"><img src="https://img.shields.io/badge/documentation-8%20pages-7E858F" alt="Documentation: 8 pages"></a>
  <a href="https://github.com/zhucongx/LatticeMonteCarlo/releases/tag/tutorial"><img src="https://img.shields.io/badge/tutorial-PDF-C8423B" alt="Tutorial: PDF"></a>
</p>

<p align="center">
  <a href="docs/README.md#a-first-run">A first run</a> ·
  <a href="docs/README.md">Documentation</a> ·
  <a href="https://github.com/zhucongx/LatticeMonteCarlo/releases/tag/tutorial">Tutorial</a> ·
  <a href="#build">Build</a> ·
  <a href="#papers">Papers</a>
</p>

<p align="center">
  <img src="docs/figures/clustering.webp" width="760" alt="Animation of a KMC run at 450 K: in a periodic box of an Al-Mg-Zn alloy, nearly half of the scattered Mg and Zn atoms gather in seven clusters while the energy of the box falls by 27 eV within 1.1 s.">
</p>

<p align="center">
  <i>Clusters form in a KMC run of an Al-Mg-Zn alloy at 450 K (Mg orange, Zn blue, Al not shown); the time is that of an alloy which keeps the <a href="docs/methods.md#time-and-vacancy-concentration">vacancies</a> of its solid solution in equilibrium. <a href="docs/README.md#a-first-run">A first run</a> shows how it is done.</i>
</p>

## Papers

The model and the methods of the program are described in three papers:

1. Z. Xi, M. Zhang, L. G. Hector Jr., A. Misra, L. Qi, *Mechanism of local lattice distortion effects on vacancy migration barriers in fcc alloys*, Physical Review Materials **6**, 073601 (2022), [doi:10.1103/PhysRevMaterials.6.073601](https://doi.org/10.1103/PhysRevMaterials.6.073601)
2. Z. Xi, L. G. Hector Jr., A. Misra, L. Qi, *Kinetic Monte Carlo simulations of solute clustering during quenching and aging of Al–Mg–Zn alloys*, Acta Materialia **269**, 119795 (2024), [doi:10.1016/j.actamat.2024.119795](https://doi.org/10.1016/j.actamat.2024.119795)
3. Z. Xi, L. G. Hector Jr., A. Misra, L. Qi, *Multiscale modeling of vacancy-cluster interactions and solute clustering kinetics in multicomponent alloys*, npj Computational Materials **11**, 365 (2025), [doi:10.1038/s41524-025-01840-x](https://doi.org/10.1038/s41524-025-01840-x)

> [!NOTE]
> This README, the [documentation](docs/README.md) and the [tutorial](https://github.com/zhucongx/LatticeMonteCarlo/releases/tag/tutorial) describe how to use the program. For the model, its derivation and its results, please refer to the papers.

## What it does

LatticeMC runs lattice Monte Carlo simulations of substitutional fcc alloys: kinetic Monte Carlo (KMC) of atoms that move by jumps of a vacancy, canonical Monte Carlo (CMC), and simulated annealing (SA). Two further methods work on the files of a run: `Ansys` analyzes the clusters in its configurations, and `Reformat` converts the configurations.

The energy is a cluster expansion, and the barrier of a jump follows from a quartic polynomial for the energy along its path. The coefficients of both come from a JSON file.

| | [`simulation_method`](docs/methods.md) | What it does |
|---|---|---|
| **KMC** | `KineticMcFirstSerial`, `KineticMcFirstMpi`, `KineticMcSecondSerial`, `KineticMcSecondMpi`, `KineticMcSecondOmpi` | Atoms move by the jumps of a vacancy, at one temperature or along a time-temperature table, with the residence time algorithm of first or second order |
| **CMC** | `CanonicalMcSerial`, `CanonicalMcOmp` | Two atoms change places with the Metropolis probability, at a constant temperature |
| **SA** | `SimulatedAnnealing` | The steps of CMC while the temperature falls, in search of a configuration of low energy |
| **Analysis** | `Ansys`, `Reformat` | The clusters in the configurations of a run, the binding energies of a vacancy, and the time it needs to escape; conversion of the configurations |

<table align="center">
  <tr>
    <td align="center" width="33%">
      <a href="docs/input-files.md#time-temperature-table"><img src="docs/figures/tile_quench.webp" width="240" alt="Animation of a box of Mg and Zn atoms in which clusters form during a quench."></a><br>
      <b>Quench and aging</b><br>
      <sub>KMC along a <a href="docs/input-files.md#time-temperature-table">time-temperature table</a></sub>
    </td>
    <td align="center" width="33%">
      <a href="docs/methods.md#kinetic-monte-carlo"><img src="docs/figures/tile_vacancy_jumps.webp" width="240" alt="Animation of single jumps: Al, Mg and Zn atoms jump into the vacancy one after the other."></a><br>
      <b>One jump at a time</b><br>
      <sub>a step of <a href="docs/methods.md#kinetic-monte-carlo">KMC</a> is a jump of the vacancy</sub>
    </td>
    <td align="center" width="33%">
      <a href="docs/analysis.md#escape-of-a-vacancy"><img src="docs/figures/tile_trapped_vacancy.webp" width="240" alt="Animation of a vacancy that moves among clusters; a red line shows its path."></a><br>
      <b>A vacancy among clusters</b><br>
      <sub>where they <a href="docs/analysis.md#escape-of-a-vacancy">hold it</a>, and for how long</sub>
    </td>
  </tr>
  <tr>
    <td align="center">
      <a href="docs/analysis.md#what-a-cluster-is"><img src="docs/figures/tile_frame_fields.webp" width="240" alt="Animation of seven clusters in a box that turns, each cluster in its own color."></a><br>
      <b>Clusters</b><br>
      <sub>found and measured by <a href="docs/analysis.md#what-a-cluster-is"><code>Ansys</code></a></sub>
    </td>
    <td align="center">
      <a href="docs/methods.md#simulatedannealing"><img src="docs/figures/tile_annealing.webp" width="240" alt="Animation of scattered Mg and Zn atoms that gather into one compact cluster."></a><br>
      <b>Simulated annealing</b><br>
      <sub>the <a href="docs/methods.md#simulatedannealing">arrangement</a> of lowest energy</sub>
    </td>
    <td align="center">
      <a href="docs/model.md#barrier"><img src="docs/figures/tile_jump_path.webp" width="240" alt="Animation of a Mg atom that jumps into a vacancy and back, among their Al neighbors."></a><br>
      <b>Barriers</b><br>
      <sub>of every jump, from the atoms <a href="docs/model.md#barrier">around it</a></sub>
    </td>
  </tr>
</table>

## Documentation

The [documentation](docs/README.md) describes how to use the program:

- [Methods](docs/methods.md): what every method does, how it is started, and how fast it is
- [Parameters](docs/parameters.md): every key of the parameter file
- [Input files](docs/input-files.md) and [output files](docs/output-files.md): their formats, and every column of the logs
- [Analysis](docs/analysis.md): clusters, binding energies of vacancies, and escape times
- [Restarting](docs/restart.md): how to continue a run, and how to repeat one
- [Model](docs/model.md): how energies and barriers are computed

A [tutorial](https://github.com/zhucongx/LatticeMonteCarlo/releases/tag/tutorial) (PDF) explains how the energy is computed and how the simulations run.

## Requirements

- A compiler with C++20 and OpenMP, and CMake 3.14 or later
- Boost (filesystem and iostreams) and MPI. Without MPI the program cannot be built, even if only the methods with one process are used
- Eigen, which is downloaded if it is not installed. nlohmann_json is always downloaded
- Optional: MKL, or another BLAS and LAPACK. MKL is taken if CMake finds it, for oneAPI after `source /opt/intel/oneapi/setvars.sh`

On Ubuntu:

```
sudo apt install build-essential cmake libopenmpi-dev libboost-all-dev libeigen3-dev libblas-dev liblapack-dev
```

On macOS with Homebrew, where `libomp` gives Apple Clang OpenMP:

```
brew install cmake boost open-mpi libomp eigen
```

## Build

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The executable is `bin/lmc.exe` on every platform. `./build.sh r d` does the same in a new directory `cmake-build`. Its first argument is the build type (`r` Release, `d` Debug) and its second one the compiler (`d` default, `g` gcc, `c` clang, `i` icc, `o` icx, `m` mpicc); further arguments are compiler flags.

## Tests

The unit tests need no input files. GoogleTest is downloaded when they are configured. They can be started with `ctest` in the directory `build` as well:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLMC_BUILD_TESTS=ON
cmake --build build -j
bin/lmc_test.exe
```

## Run

```
bin/lmc.exe -p param.txt
```

A run reads a parameter file and the files it names. `script/` has a sample parameter file for every kind of run; the input files that the samples name are not part of the repository. [A first run](docs/README.md#a-first-run) goes through a CMC and a KMC run, and [Methods](docs/methods.md) says which methods are started with `mpirun`.

## Layout of the repository

| Directory | Content |
|---|---|
| `lmc/` | The sources: configurations (`cfg`), energies and barriers (`pred`), the simulation methods (`mc`), the analysis (`ansys`), and the parameter file and the start of a run (`api`). The unit tests are in `lmc/<module>/test/` |
| `docs/` | The documentation. `docs/tutorial/` has the sources of the [tutorial](https://github.com/zhucongx/LatticeMonteCarlo/releases/tag/tutorial); it is a submodule that points to a private repository |
| `script/` | Sample parameter files, and `restart.py`, which prepares the restart of a KMC run |
| `cmake/` | CMake modules |
| `experimental/` | Programs that try out methods which are not part of `lmc.exe`; a submodule that points to a private repository |
| `legacy/` | Old code that is not built, among it the energy and barrier predictors of version 1 and their tests, which read the coefficient files of that version; `legacy/pred/` and `legacy/cfg/` keep the paths they had in `lmc/` |

The two submodules are not needed to build or run the program, and a clone leaves their folders empty. Where `experimental/` is checked out, its programs are built together with `lmc.exe`.
