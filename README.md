Build by

```
#!bash

make
```

input file format:

```
#!bash

quantity to calculate # can be 'cond', 'cisp' or 'she'
model type # can be 'wann' or 'tb'
nk_x nk_y nk_z # number of kpoints along x,y,z directions
ngamma gamma_s gamma_f #number of gamma values, initial gamma and final gamma; if ngamma <0 then the following line contains the list of gamma values
E_f # the fermi level
n_even #number of even formulas to evaluate
formula_1 ... # a list of the even formulas, 1 means Boltzman, 2 means the constant Gamma formula
n_odd #number of odd formulas to evaluate
formula_1, formula_2... # can be either 1 or 2
epsilon # used for delta function broadening
n_projs # number of projections on atoms
list of atom indeces # 0 means total
```

