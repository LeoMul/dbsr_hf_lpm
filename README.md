# DBSR_HF
A B-Spline Dirac-Hartree-Fock code [[Zatsarinny and Froese Fischer CPC **202**, 287 (2016)](https://doi.org/10.1016/j.cpc.2015.12.023)]

Modifications by LPM:
- better support for grasp wavefunctions (namely the sign convention differences)
- larger configuration expansions supported by increasing the length of the conf variable
- the atomic state energies for `term=jj` (CI between the states of the c-file) are not calculated by default, activate with `CI=1`. The calculation is much faster than in the original code (marked `LPM-STATES` in the source, new file `hf_MOD_state_matrix.f90`), and the off-diagonal Breit matrix elements, which the original code added to the diagonal, are now correct.
- added fixed and adaptive orbital damping for the SCF iterations, activate with e.g. `acc=0.4` for fixed damping or `acc_adapt=1` for adaptive (off by default).
- the log now lists the orbital energies of the initial estimates (file/hydrogenic value and `<F>`, the expectation value of the DF operator built from the initial orbitals) before the first iteration.
- faster matrix construction and eigensolver (marked `LPM-SPEED` in the source); the SCF algorithm is unchanged. Only the required eigenvector is computed, with a warning and fallback to the full `dsygv` if its eigenvalue is nearly degenerate with a neighbour.

Consult the original publication and the [user guide](https://github.com/compas/dbsr_hf/blob/master/DBSR_HF_user-guide.pdf) for details.

Installation is carried out through a simple `> make` in the DBSR_HF source folder. The gfortran compiler is used by default - please edit the makefile FC variable and associated flags to customize the build. 
