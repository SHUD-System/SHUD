# Simulator of Hydrologic Unstructured Domains (SHUD)

# Relation with PIHM family


## SHUD v1.0 (2019.12)

MODIFICATIONS/ADDITIONS in SHUD V1.0 from previous PIHM family.

  0. Change the language and structure of code from C to C++.
  1. Update the CVODE from v2.2 to v5.0.
  2. Support OpenMP Parrallel computing.
  3. Change the input/output format. Check the Manual of SHUD on github.
  4. Change the structure of River.
  5. The functions to handle the time-series data, including forcing, LAI,
     Roughness Length, Boundary Condition, Melting factor.
  6. Lake Module is added into the hydrological process.

## SHUD v2.0 (2022.04)

MODIFICATIONS/ADDITIONS from v1.0

1. Update to SUNDIALS 6.x
2. The units of forcing input.  
   1. Forcing data: Precipitation (mm/day), Temperature (C), Windspeed (m/s), Radiation (w/m2), Relative Humidity (0~1), Pressure (kPa).
   2. Landcover parameters: Rough (Manning's Roughness) from [day m^{1/3}] to [s m^{1/3}].
   3. River parameters: Rough (Manning's Roughness) from [day m^{1/3}] to [s m^{1/3}].
3. Add the Bucket Lake model. Water balance of a lake is: $ ds/dt = P + Q_surf + Q_sub + R_in - R_out - E $
4. Change of the names of inputfile .sp.rivseg(v2.0), instead of .sp.rivchn (v1.0)
5. The calculation of ET, particularly the Potential Evapotranspiration from Pennman-Monteith Equation.
6. More calibration parameters are open now. Total number is 38 or more.
7. Format of files:
    1. The number of columns of *.sp.att* file to 9 columns, that is "INDEX	SOIL	GEOL	LC	FORC	MF	BC	SS  iLake"
    2. Three table exist in the *.sp.riv* file: ggggRiver, parameter, points. Head of three tables are: **River**(Index	Down	Type	Slope	Length	BC), **Parameters**(Index	Depth	BankSlope	Width	Sinuosity	Manning	Cwr	KsatH	BedThick), **Points**(From.x	From.y	From.z	To.x	To.y	To.z)
    3. Change of the *.cfg.ic* file format, since the initial condition for lake stage is added. Three table (v2.0) (element, river reach and lake) exist within the file, instead of two tables (v1.0).
8. Temporary permafrost parameterization scheme is added; yet, the testing and validation is on the track.
9. Temperature decreases as elevation increases, dT/dz = 0.00065  Adiabatic Lapse Rate 6.5 [$K/km$]
99. Lots of bugs are fixed. 

 


## SHUD v2.2 (2026.10)

OpenMP CPU acceleration. MODIFICATIONS/ADDITIONS from v2.0 (developed under the tag `cpu-accel-v1.1.1`). The physics and the input/output file formats are unchanged. How to build and run the parallel model is described in `OpenMP_Guide.md`.

1. Parallel computing.
   1. The right-hand side of the ODE system (fluxes of elements, river segments and lakes) is evaluated in parallel. Shared writes between threads were removed and all cross-element sums are accumulated in a fixed order, so the result does not depend on the number of threads.
   2. The vector operations inside CVODE are parallel. Element-wise operations use the SUNDIALS OpenMP vector; sums and norms are replaced by SHUD's own order-preserving versions (`src/Model/MD_nvec_hybrid.cpp`). See `OpenMP_NVector_Determinism.md`.
   3. Measured on a 40,046-element mesh with 16 threads: about 2.6 times faster than the serial model with the default build, about 3.6 times with `SHUD_NVEC_DETRED=1`.
   4. The former OpenMP code path (`src/ModelData/MD_f_omp.cpp`) is removed. `make shud_omp` now builds the new one.
   5. Internal changes that serve the above: the RHS is reorganized into `src/Model/MD_rhs_core.cpp`, the element data used by the RHS are stored as contiguous arrays (`src/ModelData/MD_layout.hpp`), and the element/river/lake neighbour lists are built once at start (`src/ModelData/MD_adjacency.cpp`).
2. Build.
   1. `./configure` installs SUNDIALS/CVODE 6.0.0 into `./InstallSundials` (before: `~/sundials`), and does nothing if it is already there. The Makefile requires SUNDIALS major version 6 (tested with 6.0.0, 6.1.1, 6.4.1 and 6.7.0) and stops otherwise. Use `make SUNDIALS_DIR=...` for another location.
   2. The compiler flags are fixed to `-O2 -g -ffp-contract=off -fno-fast-math -std=c++14` (before: `-O3 -g -std=c++14`). `-ffast-math`, `-Ofast` and `-funsafe-math-optimizations` are rejected, because they break the reproducibility of the results.
   3. `HYPRE=1` builds an experimental hypre BoomerAMG linear solver and links hypre, MPI and OpenBLAS (paths: `HYPRE_INCDIR`, `HYPRE_LIBDIR`, `MPI_INCDIR`, `OPENBLAS_LIBDIR`). Off by default; the default build needs only SUNDIALS.
   4. Options of `make shud_omp`:
      - (none): parallel RHS, parallel element-wise vector operations, serial sums. Output is bit-identical to the serial-vector build.
      - `SHUD_NVEC_DETRED=1`: sums are parallel too, in a fixed tree. Fastest. Output is identical at every thread count, but not bit-identical to the other builds.
      - `SHUD_USE_OPENMP_NVECTOR=0`: serial vectors; only the RHS is parallel.
      - `SHUD_ENABLE_OPENMP_RHS=0`: serial RHS.
      - `SHUD_NVEC_HYBRID=0`: refused unless `SHUD_ALLOW_CONFIG_D=1`, because the output would depend on the number of threads.
   5. A plain `make` builds the serial model (`make all`).
   6. New targets: `make shud_asan` (AddressSanitizer + UndefinedBehaviorSanitizer build), `make libshud.a`, and the self-tests `make smoke_configd`, `make test_adjacency_fallback`.
3. Run.
   1. `NUM_OPENMP` in `.cfg.para` sets the number of threads of the CVODE vector layer.
   2. The environment variable `SHUD_RHS_THREADS` sets the number of threads of the RHS. If it is not set, `NUM_OPENMP` is used (`OMP_NUM_THREADS` in the serial-vector build).
   3. `OMP_PROC_BIND` should be set (e.g. `close`). If it is not, a warning is printed and the NUMA-aware memory initialization is skipped.
   4. `SHUD_SPGMR_MAXL` sets the maximum Krylov dimension of the linear solver. Accepted values: 5, 10, 15, 20, 30. If it is not set, the SUNDIALS default is used, as before. Setting it changes the solver's path, so the results differ slightly from the default.
4. Output. Two new text files in the output directory: `cvode_stats.txt` (CVODE solver statistics) and `nfcall.txt` (number of RHS evaluations).
5. Options for development and diagnosis. All are off by default, and the model output is the same as without them unless noted.
   1. Build options: `SHUD_DUMP_RHS=1` (snapshots of the RHS; controlled at run time by `SHUD_DUMP_OUTPUT_DIR`, `SHUD_DUMP_CASE_ID`, `SHUD_DUMP_SITE`, `SHUD_DUMP_FNAME_SUFFIX`, `SHUD_DUMP_T_VALUES`, `SHUD_DUMP_T_TOL`), `EXTRA_CXXFLAGS=-DSHUD_ENABLE_DIAGNOSTICS` (more keys in `cvode_stats.txt`), `SHUD_ENABLE_PROFILE=1` (wall-clock timers, written to `profile_B0.yaml` in the output directory; sources in `tools/profile/`).
   2. Environment variables: `SHUD_NVEC_PROF`, `SHUD_DUMP_CV_Y`, `SHUD_TELEMETRY_TSV`, `SHUD_ADJACENCY_LOG`.
   3. Experimental solver settings, which **change the results**: `SHUD_LINSOL=amg` (hypre BoomerAMG linear solver in place of SPGMR; needs a build with `HYPRE=1`; tested and not adopted), `SHUD_AMG_TOL`, `SHUD_CVODE_RELTOL`, `SHUD_CVODE_EPSLIN`.
6. Bugs fixed.
   1. Division by zero in the accumulated-temperature average when the queue is empty (`src/classes/AccTemperature.hpp`).
   2. Memory leaks at the end of a run in `Model_Data`, the lake and the time-series classes; uninitialized pointers in `FloodAlert`, `Model_Data` and the lake classes.
   3. **Flux outputs were taken from a stale evaluation. This fix changes the results.** The flux arrays written to the output files (`*.rivq*.dat`, `*.eleq*.dat`, `*.elev*.dat`) were whatever the last right-hand-side call inside CVODE had left behind. That call is made at a time later than the output time and on a perturbed state, not on the solution. The fluxes are now evaluated once more on the solution at the output time before they are written (`Model_Data::recompute_for_output`). The evapotranspiration step reads the same cached state (`uYsf`, `uYus`, `uYgw`), so it is corrected as well, and the state variables change slightly as a consequence.
      - On the `ccw` example (10 days): discharge of individual river reaches changes by up to 13%, the sum over all reaches by 0.3%, the reach with the largest flow by 0.03%; surface lateral flux and infiltration during light rain, which were reported as non-zero, are now zero or much smaller; state variables change by less than 1e-3 m, except at one element (about 4e-3 m).
      - Not applied in the uncoupled mode (`-g`).

The full development record (benchmarks, validation tools, decisions) is in https://github.com/DankerMu/SHUD-OpenMP.


## SHUD v2.2.1 (2026.10)

Bug fixes only. The results of the examples are unchanged.

1. Bugs fixed.
   1. The per-edge flux outputs (`*.eleqsub1-3`, `*.eleqsurf1-3`) are switched on by `DT_QE_SUBX` / `DT_QE_SURFX` but were written at the interval of `DT_QE_SUB` / `DT_QE_SURF`. With `DT_QE_SUB 0` (or `DT_QE_SURF 0`) the model stopped with a data-consistency error. They now use their own interval (`src/ModelData/MD_initialize.cpp`).
   2. Lake initialization (`src/ModelData/MD_Lake.cpp`): the list of river reaches flowing into a lake was sized with a 0-based lake index and filled with a 1-based one, which wrote beyond the array when lakes have different numbers of inflow reaches; the lake area was summed from the wrong element. Neither value is used by the solver.
   3. `slope[1]` and `slope[2]` of an element were divided by the distance to the first edge instead of their own edge (`src/classes/Element.cpp`). The field is not used by the solver.


## SHUD v2.3 (in development)

Each change is tagged `v2.3.N` on `master`. This section lists what a user of the output files sees.

1. Flux outputs integrate the flux over the solver's internal steps (#17). **This changes the flux output files; the state outputs are unchanged.**
   1. A flux output file — `*.elev*` (per area, m/day), `*.eleq*` (m3/day), `*.rivq*` (m3/day) and the lake fluxes `*.lakq*`, `*.lakvevap`, `*.lakvprcp` — now holds, for each output interval (the `DT_*` keys of `.cfg.para`, meant to be multiples of `MAX_SOLVER_STEP`), the time integral of the flux over the solver's accepted internal steps divided by the interval: the mean flux of the interval. Before, it held the mean of the values at the ends of the solver steps of length `MAX_SOLVER_STEP`, so a flux that changed within such a step was counted at its end value only.
   2. Unchanged: file names, binary layout and units, and the state outputs (`*.eley*`, `*.rivystage`, `*.lakystage`, `*.lakatop`), which hold, as before, the mean of the values at the ends of the `MAX_SOLVER_STEP` steps. A script that multiplies a record by the interval length to get a volume needs no change; that volume is now the sum, over the solver's accepted internal steps in the interval, of step length × flux at the end of the step.
   3. Size, two-year `ccw` example with daily output: values change only where the solver splits a `MAX_SOLVER_STEP` step into several internal steps, in 58–61 of the 731 daily records of most flux files (15 in `*.elevexfil`, 33 in `*.rivqsurf`). The largest change of a value is at most 1.3 % of the file's maximum, except `*.elevetev` (2.6 %), `*.eleqsurf` (3.8 %) and `*.elevinfil` (4.9 %). Inputs that are constant within a `MAX_SOLVER_STEP` step (`*.elevprcp`, `*.elevnetprcp`, `*.elevetp`, `*.elevetic`) differ only at round-off (below 5e-15). A single record changes more at a finer output interval and in another example: two-month `ccw` with 10-minute flux output, 21 to 217 of 8640 records change, a value by up to 58 % of the file's maximum (`*.elevinfil` 58 %; 30 % in `*.elevetev`, 25 % in `*.elevrech`, 22 % in `*.eleveta`, 12 % in `*.eleqsub`, 7 % in `*.eleqsurf`, 3 to 5 % in the `*.rivq*` files); two-year `qhh` with daily output, up to 19 % (`*.elevinfil`) and at most 1.8 % in the other files.
   4. Column water balance: per element, net precipitation − evaporation − transpiration − surface and subsurface outflow, integrated from the files, now equals the sum over the accepted internal steps of step length × storage derivative at the end of the step: over the two-year run per element to 1.1e-14 of the element's gross volume, and per element and output record in a 15-day run with 10-minute output to 1.5e-14 of the largest record's gross volume. That sum still differs from the change of storage: in the two-year run, |storage change − sum| per element, summed over the elements, is 3.3 % of the summed gross volume (0.20 % in the two-year `qhh` example). The cause is in the right-hand side, not in the output (#59): the lateral groundwater flux between two elements is set to zero where the upstream element holds 0.02 m of groundwater or less (`fun_Ele_sub`), a step in the right-hand side. An element with a thin aquifer stays at that threshold; the flux at the states the solver accepts, which is what the files integrate, is then not the flux that changed the state, and `*.eleqsub` under-reports the lateral outflow of such elements. With the step replaced by a continuous ramp, as an experiment, the 3.3 % falls to 0.10 %. The order of the solver's BDF formula is not the cause (3.1 % with the order limited to 1), and tighter tolerances do not remove it (3.0 % with `RELTOL` 1e-6; 1.7 % with `ABSTOL` 1e-6 at 8.8 times the steps). A fix changes the results and needs a choice of closure; it is open in #59.
   5. Cost: one extra flux evaluation for each additional internal step within a `MAX_SOLVER_STEP` step (2 % more right-hand-side evaluations in the example).
   6. The uncoupled mode (`-g`) does not accumulate: its flux outputs are unchanged, the values at the ends of the steps (checked: 30-day `ccw`, every output file except `*.time.csv` byte-identical).
   7. New self-test `make test_flux_integral`, run by `make test`.
