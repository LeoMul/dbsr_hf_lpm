# DBSR_HF
A B-Spline Dirac-Hartree-Fock code [[Zatsarinny and Froese Fischer CPC **202**, 287 (2016)](https://doi.org/10.1016/j.cpc.2015.12.023)]

Modifications by LPM: 
better support for grasp wavefunctions (namely the sign convention differences)
larger configuration expansions supported by increasing the length of the conf variable
deactivate CI for EAL, have a faster code handle this.

Consult the original publication and the [user guide](https://github.com/compas/dbsr_hf/blob/master/DBSR_HF_user-guide.pdf) for details.

Installation is carried out through a simple `> make` in the DBSR_HF source folder. The gfortran compiler is used by default - please edit the makefile FC variable and associated flags to customize the build. 
