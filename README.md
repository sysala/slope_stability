# Slope Stability in MATLAB

This repository contains MATLAB scripts for analyzing **slope stability problems** in 2D and 3D using the **Limit Load (LL)** and **Shear Strength Reduction (SSR)** methods. The code supports various configurations of **finite elements**, **material models**, **continuation methods**, and **linear solvers**.

---

## GNU Octave implementation

The companion GNU Octave implementation, [Beremi/slope_stability_octave](https://github.com/Beremi/slope_stability_octave), is included as a git submodule in the `slope_stability_octave/` folder, pinned to the matching Octave revision. It runs the same drivers without a MATLAB license (Octave + OpenBLAS + librsb + HYPRE).

```bash
git clone --recurse-submodules https://github.com/sysala/slope_stability.git
# or, in an existing clone:
git submodule update --init
```

Note that the source archives GitHub attaches to releases do not contain the submodule content.

---

## 📁 Repository Structure (folder 'slope_stability')

- **`slope_stability_*.m`: Main driver scripts for slope simulations in different configurations.**
- `SIOPT_*.m`: Scripts for experiments presented in the SIOPT paper. 
- **`agmg/`: Expected to contain [AGMG](https://agmg.eu/) library (see below).**
- `+ASSEMBLY`: Assembly of stiffness matrices and force vectors.
- `+CONSTITUTIVE_PROBLEM`: Material model and yield criteria.
- `+CONTINUATION`: Implementation of continuation strategies.
- `+LINEAR_SOLVERS`: Preconditioners and iterative/direct linear solvers.
- `+MESH`: Mesh generators (2D) and mesh loaders (3D).
- `+NEWTON`: Newton solvers for nonlinear systems.
- `+VIZ`: Visualization of strains, stresses, displacements, etc.
- `docs/`: Additional MATLAB binding documentation.
- `mex/`: C++ sources for MATLAB MEX bindings.
- `scripts/`: Auxiliary non-entry MATLAB scripts.
- `meshes/`: Contains prepared 3D meshes in HDF5 format.


---

## ⚙️ Dependencies

- **MATLAB** (recommended version R2020b or newer).
- [**AGMG** (Algebraic Multigrid)](https://agmg.eu/) – *Optional but recommended* for best performance.
  - AGMG is **not open-source**, but an **academic license is available for free** upon request.
  - After obtaining AGMG, place the files (for linux its 'agmg.m, dmtlagmg.mexa64, zmtlagmg.mexa64') into `agmg` folder in the  'slope_stability' directory of the repository.

---

## 🚀 How to Run

### 1. Choose a script

Main scripts are located directly in the 'slope_stability' root:
- `slope_stability_2D_homo_LL.m`
- `slope_stability_2D_homo_SSR.m`
- `slope_stability_2D_Kozinec_LL.m`
- `slope_stability_3D_homo_SSR.m`
- etc.

Each script corresponds to a different setting (2D/3D, homogeneous/heterogeneous, LL/SSR method).

---

### 2. AGMG Usage

AGMG usage is controlled by solver type `DFGMRES_AGMG`:

```matlab
%% Defining linear solver
agmg_folder = 'agmg'; % Make sure this folder exists and contains AGMG
solver_type = 'DFGMRES_AGMG'; % Type of solver: "DIRECT", "DFGMRES_ICHOL", "DFGMRES_AGMG"
```

If AGMG is not available, the code falls back to `DFGMRES_HYPRE_BOOMERAMG` when the HYPRE MEX file has been built (see below), and otherwise to `DFGMRES_ICHOL`. We recommend building HYPRE BoomerAMG: incomplete Cholesky can break down or stall on the 3D problems.

---

### 3. Selecting Mesh

#### For 2D Simulations
Meshes are generated internally based on geometry parameters (`x1`, `x2`, `y1`, `y2`, `h`, etc.) using:

```matlab
[coord, elem, ...] = MESH.mesh_P1_2D(...);
% or
[coord, elem, ...] = MESH.mesh_P2_2D(...);
```

#### For 3D Simulations
Use prepared HDF5 meshes:

```matlab
file_path = 'meshes/SSR_homo_uni.h5';
[coord, elem, ...] = MESH.load_mesh_P2(file_path);
```

You can select different levels of mesh adaptivity by commenting/uncommenting the desired file path.



---
## 🔬 HYPRE BoomerAMG Usage (OpenMP)

HYPRE BoomerAMG is available in the same slope-stability workflow as AGMG through `LINEAR_SOLVERS.set_linear_solver`.

Build once (downloads/builds HYPRE and builds MATLAB MEX binding):

```bash
./setup_hypre_mex.sh
```

Then choose BoomerAMG in a slope-stability script:

```matlab
%% Defining linear solver
agmg_folder = 'agmg';
solver_type = 'DFGMRES_HYPRE_BOOMERAMG'; % also accepted: "DFGMRES_BOOMERAMG", "BOOMERAMG"

linear_solver_tolerance = 1e-1;
linear_solver_maxit = 100;
deflation_basis_tolerance = 1e-3;
linear_solver_printing = 0;

boomeramg_opts = struct('threads', 16, 'print_level', 0, ...
    'use_as_preconditioner', true);

linear_system_solver = LINEAR_SOLVERS.set_linear_solver(agmg_folder, solver_type, ...
    linear_solver_tolerance, linear_solver_maxit, ...
    deflation_basis_tolerance, linear_solver_printing, Q, coord, boomeramg_opts);
```

Notes:
- In 3D mechanics problems, passing `coord` and `Q` enables automatic construction of elasticity near-null-space vectors and DOF function mapping for BoomerAMG.
- For scalar flow-type problems (e.g., Darcy/seepage), pass `coord=[]` (or leave near-null-space empty) and set scalar options as needed.
- Full binding API and option list: `slope_stability/docs/HYPRE_MATLAB_BINDING.md`.
- Historical AGMG vs HYPRE benchmark summary: `slope_stability/docs/AGMG_vs_HYPRE_BoomerAMG.md`.


---
## 📌 Features

These codes are focused on the solution of slope stability problems in 2D and 3D by the shear strength reduction (SSR) and limit load methods. The presented solution concept build on Davis' modifications of the methods, standard finite elements and advanced continuation techniques combined with Newton-like solvers. In particular, one can choose DAVIS A, B or C approach, P1 or P2 elements and different continutation techniques. The available folders contain various 2D and 3D problems with either homogeneous or heterogeneous geometries and will be completed stepwisely. 


---

## Numerical changes since v1.0.0

The five limit-load examples use Newton tolerance `1e-6` and allow 200
history entries including the origin. The second argument of
`CONTINUATION.LL_indirect_continuation` is now `slope_tol`. If you maintain a
custom driver, replace the former absolute increment threshold `d_t_min`
with a relative slope threshold (default `5e-3`). Set it to zero to
disable plateau detection. If the run reaches a work or state limit first,
interpret the last factor as the value at the reported work. The curve
may still be rising.

Each accepted step prints the slope `(delta_t / delta_omega) * (omega / t)`.
A linear response through the origin has slope one. The plateau test uses
the magnitude of the slope so a large decrease cannot trigger it.
The log also gives `t_check = F' * V / (f' * V)`, with forces and the
displacement increment `V` restricted to free components. The difference
`t_check - t` measures residual work per unit of external work. A persistent
gap near the plateau warrants a tighter tolerance check. This diagnostic
does not bound the error in the limit load. The history still records the
Newton factor `t`.

The P1, P2 and P4 boundary edges now pair each set of edge nodes with
its own vertices. Recompute the Franz dam and Lužec seepage solutions
if you used v1.0.0. The mesh loaders also use coordinate roundoff to
identify the fixed base and roller sides, which frees interior nodes
that were constrained in the Kozinec and Lužec meshes.

Run the regression checks from the `slope_stability/` directory.

```matlab
addpath('scripts')
test_LL_continuation
test_mesh_boundaries_2D
```

---

## 📄 Technical report

The technical report [Slope Stability in Matlab, version 1.0.0 (PDF)](docs/technical_report_v1.0.0.pdf) describes the methods, the use of the software and all benchmarks. It also documents the validation against COMSOL Multiphysics and the comparison of the MATLAB and GNU Octave implementations.

---

## 📖 How to cite

The MATLAB code and its GNU Octave implementation together form the software *Slope Stability in Matlab*, version 1.0.0. Please cite it as follows.

Stanislav Sysala, Michal Béreš, Tomáš Luber and Simona Bérešová. *Slope Stability in Matlab*, version 1.0.0 [software], 21 December 2026. Zenodo, [doi:10.5281/zenodo.25492215](https://doi.org/10.5281/zenodo.25492215). https://github.com/sysala/slope_stability/releases/tag/v1.0.0

**Version 1.0.0 is dated 21 December 2026.** This is the date of the final version of the software, archived on that day at Zenodo under the DOI above.

```bibtex
@software{slope_stability_1_0_0,
  author  = {Sysala, Stanislav and B{\'e}re{\v{s}}, Michal and Luber, Tom{\'a}{\v{s}} and B{\'e}re{\v{s}}ov{\'a}, Simona},
  title   = {Slope Stability in Matlab},
  version = {1.0.0},
  year    = {2026},
  month   = dec,
  date    = {2026-12-21},
  doi     = {10.5281/zenodo.25492215},
  url     = {https://github.com/sysala/slope_stability/releases/tag/v1.0.0}
}
```

Please cite the release that you use together with the papers on its methods, in particular:

S. Sysala, M. Béreš, S. Bérešová, T. Luber, Z. Michalec: Advanced continuation and iterative methods for slope stability analysis in 3D. Computers & Structures 315, 2025, 107842, [doi:10.1016/j.compstruc.2025.107842](https://doi.org/10.1016/j.compstruc.2025.107842)

Further papers on the methods are listed under [References](#-references).

---

## 🙏 Acknowledgement

The research was co-funded by the European Union under the project INODIN, no. CZ.02.01.01/00/23_020/0008487 and the project FESSAP, no. CZ.01.01.01/01/22_002/0000621.

---
## 📝 References

The used methods and algorithms have been developed within the following papers:

S. Sysala, M. Béreš, S. Bérešová, T. Luber, Z. Michalec: Advanced continuation and iterative methods for slope stability analysis in 3D, Computers & Structures 315, 2025, 107842, https://doi.org/10.1016/j.compstruc.2025.107842

S. Sysala, M. Béreš, S. Bérešová, J. Haslinger, J. Kružík, T. Luber: Convex Optimization Problems Inspired by Geotechnical Stability Analysis. SIAM Journal on Optimization 35(3), 1993-2016, 2025, https://doi.org/10.1137/25M1723177 

J. Karátson, S. Sysala, M. Béreš: Quasi-Newton iterative solution approaches for nonsmooth elasto-plastic problems. CAMWA 178, 61-80, 2025, [doi:10.1016/j.camwa.2024.11.022](https://doi.org/10.1016/j.camwa.2024.11.022)

S. Sysala: Advanced Continuation Methods for Limit Load and Shear Strength Reduction Methods. In P. Iványi, J. Kruis, B.H.V. Topping, (Editors), "Proceedings of the Twelfth International Conference on Engineering Computational Technology", Civil-Comp Press, Edinburgh, UK, Online volume: CCC 8, Paper 9.2, 2024, [doi:10.4203/ccc.8.9.2](http://dx.doi.org/10.4203/ccc.8.9.2)

S. Sysala, F. Tschuchnigg, E. Hrubešová, Z. Michalec: Optimization variant of the shear strength reduction method and its usage for stability of embankments with unconfined seepage. Computers and Structures 281, 2023, 107033, [doi:10.1016/j.compstruc.2023.107033](https://doi.org/10.1016/j.compstruc.2023.107033)

S. Sysala, E. Hrubešová, Z. Michalec, F. Tschuchnigg: Optimization and variational principles for the shear strength reduction method. International Journal for Numerical and Analytical Methods in Geomechanics 45, 2021, pages 2388-2407, [doi:10.1002/nag.3270](https://doi.org/10.1002/nag.3270)

J. Haslinger, S. Repin, S. Sysala: Inf-sup conditions on convex cones and applications to limit load analysis. Mathematics and Mechanics of Solids 24, 2019, pages 3331-3353, [doi:10.1142/s0218202521500330](https://doi.org/10.1177/1081286519843969)

M. Čermák, S. Sysala, J. Valdman: Efficient and flexible MATLAB implementation of 2D and 3D elastoplastic problems. Applied Mathematics and Computation 355, 2019, pages 595-614, [doi:10.1016/j.amc.2019.02.054](https://doi.org/10.1016/j.amc.2019.02.054)

S. Sysala, M. Čermák, T. Ligurský: Subdifferential-based implicit return-mapping operators in Mohr-Coulomb plasticity. ZAMM 97, 2017, pages 1502-1523, [doi:10.1002/zamm.201600215](https://doi.org/10.1002/zamm.201600215)

S. Sysala, M. Čermák, T. Koudelka, J. Kruis, J. Zeman, R. Blaheta: Subdifferential-based implicit return-mapping operators in computational plasticity. ZAMM 96, 2016, pages 1318-1338, [doi:10.1002/zamm.201500305](http://dx.doi.org/10.1002/zamm.201500305)

J. Haslinger, S. Repin, S. Sysala: Guaranteed and computable bounds of the limit load for variational problems with linear growth energy functionals. Applications of Mathematics 61, 2016, pages 527-564. [doi:10.1007/s10492-016-0146-6](http://dx.doi.org/10.1007/s10492-016-0146-6)

J. Haslinger, S. Repin, S. Sysala: A reliable incremental method of computing the limit load in deformation plasticity based on compliance: Continuous and discrete setting. Journal of Computational and Applied Mathematics 303, 2016, pages 156-170, [doi:10.1016/j.cam.2016.02.035](https://doi.org/10.1016/j.cam.2016.02.035)

S. Sysala, J. Haslinger, I. Hlaváček, M. Čermák: Discretization and numerical realization of contact problems for elastic-perfectly plastic bodies. PART I - discretization, limit analysis. ZAMM 95, 2015, pages 333-353, [doi:10.1002/zamm.201300112](https://doi.org/10.1002/zamm.201300112)

M. Čermák, J. Haslinger, T. Kozubek, S. Sysala: Discretization and numerical realization of contact problems for elastic-perfectly plastic bodies. PART II - numerical realization, limit analysis. ZAMM 95, 2015, pages 1348-1371, [doi:10.1002/zamm.201400069](https://doi.org/10.1002/zamm.201400069)
