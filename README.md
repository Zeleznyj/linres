Code for calculating linear response properties based on tight-binding Hamiltonians. It is mainly used with tight-binding Hamiltonians obtained from wannier90, but any tight-binding can be used. A python program for generating sd models that is also interfaced to the linear response code is also included.

## Build ##

Fortran compiler is needed (tested with ifort only) and lapack and blas libraries. If you used intel compilers you can build simply by:

```
#!bash

make
```
otherwise the makefile will have to be modified.

## Format of the input files##

Several input files are used by the program. 

The main input file:

```
#!bash

filename: input

quantity_to_calculate # can be 'cond', 'cisp' or 'she'
model_type # can be 'wann' or 'tb'
nk_x nk_y nk_z # number of kpoints along x,y,z directions
ngamma gamma_s gamma_f #number of gamma values, initial gamma and final gamma; if ngamma <0 then the following line contains the list of gamma values
nE_F E_Fc E_Fd #  Number of Fermi levels, the central fermi level, 
n_even #number of even formulas to evaluate
formula_1 ... # a list of the even formulas, 1 means Boltzman, 2 means the constant Gamma formula
n_odd #number of odd formulas to evaluate
formula_1 ...  # can be either 1 or 2
epsilon # used for delta function broadening
n_projs # number of projections on atoms
list of atom indeces # 0 means total
```

## Input for the sd_model ## is given in an .ini like syntax. There are two sections [structure] and [tb]. Within each section order of the keywords is irrelevant. Keywords and values are separated by =. The filename is model.in

[structure]

* dim - number of dimensions of the lattice, can be 1,2 or 3 (1 not tested)
* lattice - the lattice vectors
* lattice_scale - scaling factor for all lattice vectors
* n_atoms - number of atoms
* atoms - list of atoms

[tb] 

* hopping - the value of hopping parameter
* exchange - the exchange parameter
* mag_moms - magnetic moments in the cartesian coordinates
* nns - how many nearest neighors to consider. If this is 2 then we consider nearest and the next nearest neighbor, etc.
* nn_scaling - if nns>1 then this determines how are the hopping parameters for the more distant neighbors scaled. Currently only '2' is supported which means they scale as 1/dist^2

Example:


```
[structure]
lattice = 
      1      0        0
    -1/2  sqrt(3)/2   0
      0      0        1
lattice_scale = 1
n_atoms = 6
atoms =  
   0.6610000      0.8220000   0.0
   0.178000       0.339000    0.0
   0.6610000      0.339000    0.0
   0.339000       0.178000    0.5
   0.8220000      0.6610000   0.5
   0.339000       0.6610000   0.5
dim = 3

[tb]
hopping = -1
nns = 5
nn_scaling = 2
exchange = 1.7
mag_moms = 
     0      2  0 
     1.732 -1  0 
    -1.732 -1  0 
     0      2  0 
     1.732 -1  0  
    -1.732 -1  0 
```
## Run ##

```
#!

 linres.x
```

 this produces a linres_out file.