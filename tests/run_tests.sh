#!/bin/bash

#----------- PARAMETERS----------------
#location of the linres variable
linres=../../../linres.x

#location of the testdir
testdir=.

#folder in which the output is saved
outdir=./test_run

#mpicommand="mpirun -bind-to core"
#number of MPI processes: NPROC from the environment (default 6), e.g. NPROC=12 ./run_tests.sh
mpicommand="mpirun -n ${NPROC:-6}"
#----------------------------------------

if [ $# -eq 0 ]; then
    calc=all
else
    calc=$1
fi

cd $testdir

mkdir -p $outdir/GaAs
mkdir -p $outdir/NiMnSb
mkdir -p $outdir/Pt
mkdir -p $outdir/Pt_omx

cd files

if [ $calc = "all" ] || [ $calc = "GaAs" ]; then

    echo "running GaAs tests"
    cd GaAs

    $mpicommand $linres -i input_she.json > ../../$outdir/GaAs/she_out

    $mpicommand $linres -i input_cond.json > ../../$outdir/GaAs/cond_out

    $mpicommand $linres -i input_cond_f1.json > ../../$outdir/GaAs/cond_out_f1

    $mpicommand $linres -i input_cond_f0.json > ../../$outdir/GaAs/cond_out_f0

    cd ..
fi

if [ $calc = "all" ] || [ $calc = "NiMnSb" ]; then
    echo "running NiMnSb tests"
    cd NiMnSb

    $mpicommand $linres -i input_cond_w90.json > ../../$outdir/NiMnSb/cond_out_w90
    $mpicommand $linres -i input_cond_FPLO.json > ../../$outdir/NiMnSb/cond_out_FPLO

    $mpicommand $linres -i input_cisp_w90.json > ../../$outdir/NiMnSb/cisp_out_w90
    $mpicommand $linres -i input_cisp_FPLO.json > ../../$outdir/NiMnSb/cisp_out_FPLO

    $mpicommand $linres -i input_cond2_w90.json > ../../$outdir/NiMnSb/cond2_out_w90
    $mpicommand $linres -i input_cond2_FPLO.json > ../../$outdir/NiMnSb/cond2_out_FPLO

    $mpicommand $linres -i input_she2_FPLO.json > ../../$outdir/NiMnSb/she2_out_FPLO

    $linres -i input_k_resolved_FPLO_2d.json 
    mv k_resolved.out ../../$outdir/NiMnSb/k_resolved_2d_out.out
    mv k_resolved.spec ../../$outdir/NiMnSb/k_resolved_2d_out.spec
    $linres -i input_k_resolved_FPLO_3d.json
    mv k_resolved_3d.out ../../$outdir/NiMnSb/k_resolved_3d_out.out
    mv k_resolved_3d.spec ../../$outdir/NiMnSb/k_resolved_3d_out.spec

    cd ..
fi

if [ $calc = "all" ] || [ $calc = "Pt" ]; then
    echo "running Pt tests"
    cd Pt

    # reference outputs are in out_ref_0.4.30/Pt (no reference for the
    # _manual and spectrum runs; they only check that the calculation runs)
    for name in SHE_FPLO SHE_Wannier90 OHE_FPLO OHE_Wannier90 OHE_Wannier90_manual spectrum_FPLO; do
        $mpicommand $linres -i input_$name.json > ../../$outdir/Pt/linres_$name.out
    done
    # the spectrum calculation writes its result to k_resolved.out/.spec
    mv k_resolved.out ../../$outdir/Pt/spectrum_FPLO_k_resolved.out
    mv k_resolved.spec ../../$outdir/Pt/spectrum_FPLO_k_resolved.spec

    cd ..
fi

if [ $calc = "all" ] || [ $calc = "Pt_omx" ]; then
    # OpenMX CWF model (openmx_model.f90), Pt fcc NC+SOC, truncated 5x5x5 R-box
    # references: out_ref_openmx/Pt_omx
    echo "running Pt_omx tests"
    cd Pt_omx

    $mpicommand $linres -i input_she.json > ../../$outdir/Pt_omx/she_out
    $mpicommand $linres -i input_cond.json > ../../$outdir/Pt_omx/cond_out
    $mpicommand $linres -i input_cisp.json > ../../$outdir/Pt_omx/cisp_out
    $mpicommand $linres -i input_cond_omega.json > ../../$outdir/Pt_omx/cond_omega_out
    $mpicommand $linres -i input_she_shortest.json > ../../$outdir/Pt_omx/she_shortest_out

    cd ..
fi

if [ $calc = "all" ] || [ $calc = "openmx_pao" ]; then
    # non-orthogonal PAO model (openmx_pao_model.f90): synthetic exact-equivalence
    # tests, compared with each other (no reference files), see openmx_pao/run_equivalence.sh
    echo "running openmx_pao tests"
    # $linres and $outdir are relative to tests/files/<material> unless absolute
    case $linres in /*) lp=$linres ;; *) lp=$(readlink -f GaAs/$linres) ;; esac
    case $outdir in /*) op=$outdir/openmx_pao ;; *) op=$(readlink -m GaAs/../../$outdir/openmx_pao) ;; esac
    NPROC=${NPROC:-6} ../openmx_pao/run_equivalence.sh $lp $op
fi
