#!/bin/bash
linres=/home/zeleznyj/bin/wannier-linear-response-devel/linres.x
mpicommand="mpirun -bind-to core"

$mpicommand $linres -i input_she.json > she_out

$mpicommand $linres -i input_cisp.json > cisp_out

$mpicommand $linres -i input_cond.json > cond_out

$mpicommand $linres -i input_cond_f1.json > cond_out_f1

$mpicommand $linres -i input_cond_f0.json > cond_out_f0
