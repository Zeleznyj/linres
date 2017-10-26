Linear response
================

Code for calculating linear response properties based on tight-binding Hamiltonians. It is mainly used with tight-binding Hamiltonians obtained from wannier90, but any tight-binding can be used. A python program for generating sd models that is also interfaced to the linear response code is also included.

Build
-----

Fortran compiler is needed (tested with ifort only) and lapack and blas libraries. If you used intel compilers you can build simply by:
 
::

    make

otherwise the makefile will have to be modified.


Format of the input files
-------------------------
Several input files are used by the program. 

General input files:
^^^^^^^^^^^^^^^^^^^^^

**Filename: input**

This is the main input file.

1. quantity_to_calculate : can be 'cond', 'cisp' or 'she'
#. model_type : can be 'wann' or 'tb'. 'wann' mean a Wannier90 output is used as input for the code. 'tb' means the output of the tight-binding model
#. nk_x nk_y nk_z : number of kpoints along x,y,z directions
#. ngamma gamma_s gamma_f : number of gamma values, initial gamma and final gamma. If ngamma <0 then the following line contains the list of gamma values
#. nE_F E_Fc E_Fd :  Number of Fermi levels, the central fermi level, the range around the central Fermi level in which the 
#. n_even :number of even Kubo formulas to evaluate
#. formula_1 ... : a list of the even formulas, 1 means Boltzman, 2 means the constant Gamma formula
#. n_odd :number of odd Kubo formulas to evaluate
#. formula_1 ...  : can be either 1 or 2
#. epsilon : used for delta function broadening
#. n_projs : number of projections on atoms
#. list of atom indeces : 0 means no projection is being done

Example:

::

    she
    wann
    100 100 100  #number of kpoints
    5 0.19 0.23 #number of gamma values, start gamma, final gamma
    1 6.504 0.25 #Fermi level
    1 #number of even kubo formulas to evaluate
    2
    1 #number of odd Kubo formulas to evaluate
    1
    0.01 #epsilon for delta function broadening
    0 #number of projections on atoms
    0 1 2 3 4 5 6 7 8

**Filename: input_latt**

This file contains the information about the lattice.

1. overall scalling factor
2. a_1
#. a_2 
#. a_3

where a_1, a_2, a_3 are the lattice vectors in Angstrom. They are multiplied by the overal scalling factor.

Example:

::

     0.52918                                                                                                
     0.00000000     3.37100000     3.37100000                                                        
     3.37100000     0.00000000     3.37100000                                                        
     3.37100000     3.37100000     0.00000000 

**Filename: input_projs**

The current-induced spin-polarization (CISP) can be also calculated projected on individual atoms. For the Wannier mode this is done at this point by assigning atom to each wannier function. This is reasonable in some cases, but it can also happen that the Wannier functions are not centered on any atom and then this will not work, so care is needed. In any way, this is only approximate.

1. number of atoms
#. number of orbitals on atom 1
#. list of wannier orbitals that belong to atom 1
#. ... lines 2. and 3. are repeated for every atom in the system

Example for 2 atoms and 4 wannier functions on each:

::

    2                                                                                                    
    4                                                                                                    
    1 2 3 4                                                                                              
    4                                                                                                    
    5 6 7 8

For Wannier mode, the input_projs file can be generated from the Wannier90 output by the python script wann_pos.py:

::

    python wann_pos.py wann_prefix --print-projs



Input files for wannier90 mode
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Filename: input_wann**

This input file is used when the Wannier90 output is used.

1. wann_prefix:  the program will look for file with the name 'wann_prefix'_hr.dat
#. v_mode : This switch controls how the velocity operator is calculated
#. the rest of the lines contain the positions of the wannier orbitals. These are used if v_mode=1 or 2.

The v_mode switch controls how the velocity operator is calculated. Use either v_mode=1 or v_mode=2. If v_mode < 0 the position matrix is used, but this feature is not finished. The positions of the wannier orbitals can be generated from the wannier90 output file ('wann_prefix'.wout) using a python script wann_pos.py by running:

::

    python wann_pos.py wann_prefix --print-pos

this generates a file wann_pos, which contains the wannier centers for all the wannier orbitals.

Example for input file with 4 wannier functions: 

::

    WF1                                                                                                  
    2                                                                                                    
    0.0  0.0  0.0                                                                                        
    0.0  -1.6855  -1.6855                                                                                
    -1.6855  0.0  -1.6855                                                                                
    -1.6855  -1.6855  0.0 


Filename: 'wann_prefix'_hr.dat
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This file contains the wannier Hamiltonian and is generated by wannier90. Currently tested with Wannier90 version 1.2, but newer version should probably work as well.

Run
------
::

    linres.x

this produces a linres_out file. This file has an easy to read format and it can also be read by python script analyze_res.py

analyze_res python script
--------------------------

This python script can be useful for extracting data from the linres_out file. Use in python shell or script by:

::

    from analyze_res import read_result()
    res = read_result(dire,filename)

where dire is a directory where the output file is located and filename is the name of the output file. You can then access calculations for individual parameters by for example:

::

    X = res.get_result((0.001,6.501,2))

for calculation with Gamma=0.001, Ef=6.501, formula number 2. X is the linear response tensor.


    

Tight-binding model
===================

This is a simple tight-binding model which is interfaced to the linear response code. So far it can only do s-d models without spin-orbit coupling, but it could also be expanded.

Filename: model.in
-------------------

Input for the sd_model is given in an .ini like syntax. There are two sections [structure] and [tb]. Within each section order of the keywords is irrelevant. Keywords and values are separated by =. The filename is model.in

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


::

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

License
---------
This code is distributed under the MPL 2.0 license.
If the code is used in any research that leads to a publication, it would be appreciated if the code would be cited in the publication.
