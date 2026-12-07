program test_specs
!--------------------------------------------------------------------------
!Locks down the quantity_specs and formula_specs registries: these encode the
!dispatch that used to be scattered across input.f90/response.f90/eval_k.f90,
!so the values here are the behaviour-preserving contract of the refactor.
!--------------------------------------------------------------------------
use constants, only: dp, pi
use test_utils
use quantity_specs
use formula_specs
implicit none

type(quantity_spec_t) :: q
type(formula_spec_t) :: f

call init_tests('quantity_specs + formula_specs')

!---- quantity validity / op_kind / flags ----
call assert_true(quantity_is_valid('cond'),     'cond valid')
call assert_true(quantity_is_valid('cisp'),     'cisp valid')
call assert_true(quantity_is_valid('she'),      'she valid')
call assert_true(quantity_is_valid('ohe'),      'ohe valid')
call assert_true(quantity_is_valid('oree'),     'oree valid')
call assert_true(quantity_is_valid('spectrum'), 'spectrum valid')
call assert_true(.not. quantity_is_valid('bogus'),    'bogus invalid')
call assert_true(.not. quantity_is_valid('fullohe'),  'fullohe removed (invalid)')
call assert_true(.not. quantity_is_valid('cond2'),    'cond2 removed (invalid)')

q = get_quantity_spec('cond'); call assert_eq_int(q%op_kind, OP_VELOCITY, 'cond op_kind')
q = get_quantity_spec('cisp'); call assert_eq_int(q%op_kind, OP_SPIN, 'cisp op_kind')
call assert_true(q%allows_projections, 'cisp allows projections')
q = get_quantity_spec('she');  call assert_eq_int(q%op_kind, OP_ANTICOMM_SV, 'she op_kind')
q = get_quantity_spec('ohe');  call assert_eq_int(q%op_kind, OP_ANTICOMM_LV, 'ohe op_kind')
q = get_quantity_spec('cond'); call assert_true(.not. q%allows_projections, 'cond no projections')
q = get_quantity_spec('spectrum'); call assert_true(q%is_spectrum, 'spectrum is_spectrum')

!---- n_op12 (3 vector, 9 anticommutator) ----
call assert_eq_int(spec_n_op12(get_quantity_spec('cond')), 3, 'n_op12 cond')
call assert_eq_int(spec_n_op12(get_quantity_spec('cisp')), 3, 'n_op12 cisp')
call assert_eq_int(spec_n_op12(get_quantity_spec('oree')), 3, 'n_op12 oree')
call assert_eq_int(spec_n_op12(get_quantity_spec('she')),  9, 'n_op12 she')
call assert_eq_int(spec_n_op12(get_quantity_spec('ohe')),  9, 'n_op12 ohe')

!---- n_op1 (cisp scales with projections) ----
call assert_eq_int(spec_n_op1(get_quantity_spec('cond'), 1), 3, 'n_op1 cond')
call assert_eq_int(spec_n_op1(get_quantity_spec('cisp'), 1), 3, 'n_op1 cisp n_projs=1')
call assert_eq_int(spec_n_op1(get_quantity_spec('cisp'), 4), 12,'n_op1 cisp n_projs=4')
call assert_eq_int(spec_n_op1(get_quantity_spec('she'),  1), 9, 'n_op1 she')
call assert_eq_int(spec_n_op1(get_quantity_spec('spectrum'), 3), 1, 'n_op1 spectrum')

!---- tensor rank and n_X = 3**(base_rank+order) (matches old if-ladder) ----
call assert_eq_int(spec_tensor_rank(get_quantity_spec('cond'), 1), 2, 'rank cond o1')
call assert_eq_int(spec_tensor_rank(get_quantity_spec('she'),  1), 3, 'rank she o1')
call assert_eq_int(spec_n_X(get_quantity_spec('cond'), 1),  9, 'n_X cond o1')
call assert_eq_int(spec_n_X(get_quantity_spec('cond'), 2), 27, 'n_X cond o2')
call assert_eq_int(spec_n_X(get_quantity_spec('she'),  1), 27, 'n_X she o1')
call assert_eq_int(spec_n_X(get_quantity_spec('she'),  2), 81, 'n_X she o2')
call assert_eq_int(spec_n_X(get_quantity_spec('spectrum'), 0), 1, 'n_X spectrum')

!---- unit factor sanity ----
call assert_close(quantity_unit_factor('spectrum', 0, 100.0_dp), 1.0_dp/(2*pi)**3, &
                  'spectrum unit factor = 1/(2pi)^3', rtol=1.0e-12_dp)
call assert_true(quantity_unit_factor('cond', 1, 100.0_dp) < 0.0_dp, 'cond factor negative (-e)')
call assert_true(quantity_unit_factor('cisp', 1, 100.0_dp) > 0.0_dp, 'cisp factor positive')

!---- output labels ----
call assert_true(len_trim(quantity_output_label('cond', 1)) > 0, 'cond has order-1 label')
call assert_true(len_trim(quantity_output_label('she',  2)) > 0, 'she has order-2 label')
call assert_true(len_trim(quantity_output_label('oree', 2)) == 0, 'oree has no order-2 label')

!========================= formula_specs =========================
!---- response order ----
call assert_eq_int(get_formula_order(1),   1, 'order f1')
call assert_eq_int(get_formula_order(2),   1, 'order f2')
call assert_eq_int(get_formula_order(3),   1, 'order f3')
call assert_eq_int(get_formula_order(11),  1, 'order f11')
call assert_eq_int(get_formula_order(12),  1, 'order f12')
call assert_eq_int(get_formula_order(101), 1, 'order f101')
call assert_eq_int(get_formula_order(104), 1, 'order f104')
call assert_eq_int(get_formula_order(21),  2, 'order f21')
call assert_eq_int(get_formula_order(22),  2, 'order f22')
call assert_eq_int(get_formula_order(23),  2, 'order f23')

!---- required parameters ----
f = get_formula_spec(1);  call assert_true(f%needs_eps, 'f1 needs eps')
f = get_formula_spec(3);  call assert_true(f%needs_T, 'f3 needs T')
f = get_formula_spec(21); call assert_true(f%needs_T, 'f21 needs T')
f = get_formula_spec(101);call assert_true(f%needs_omega, 'f101 needs omega')
f = get_formula_spec(2);  call assert_true(.not. f%needs_eps .and. .not. f%needs_T, 'f2 needs nothing')

!---- velocity-derivative need ----
f = get_formula_spec(21); call assert_true(.not. f%needs_curvature, 'f21 no curvature')
f = get_formula_spec(22); call assert_true(f%needs_curvature, 'f22 needs curvature')
f = get_formula_spec(23); call assert_true(f%needs_curvature, 'f23 needs curvature')

!---- gamma-scaling kind (drives eval_k distribution) ----
f = get_formula_spec(1);  call assert_eq_int(f%gamma_kind, GAMMA_INV,   'f1 GAMMA_INV')
f = get_formula_spec(3);  call assert_eq_int(f%gamma_kind, GAMMA_INV,   'f3 GAMMA_INV')
f = get_formula_spec(21); call assert_eq_int(f%gamma_kind, GAMMA_INV2,  'f21 GAMMA_INV2')
f = get_formula_spec(23); call assert_eq_int(f%gamma_kind, GAMMA_INV2,  'f23 GAMMA_INV2')
f = get_formula_spec(101);call assert_eq_int(f%gamma_kind, GAMMA_OMEGA, 'f101 GAMMA_OMEGA')
f = get_formula_spec(2);  call assert_eq_int(f%gamma_kind, GAMMA_PER,   'f2 GAMMA_PER')
f = get_formula_spec(11); call assert_eq_int(f%gamma_kind, GAMMA_PER,   'f11 GAMMA_PER')

!---- kernel selector ----
f = get_formula_spec(1);  call assert_eq_int(f%kernel, KERNEL_LINRES, 'f1 LINRES')
f = get_formula_spec(21); call assert_eq_int(f%kernel, KERNEL_BOLTZ2, 'f21 BOLTZ2')

!---- validity (24 and unknowns are not registered) ----
f = get_formula_spec(1);   call assert_true(f%valid, 'f1 valid')
f = get_formula_spec(24);  call assert_true(.not. f%valid, 'f24 not registered')
f = get_formula_spec(999); call assert_true(.not. f%valid, 'f999 invalid')

call finish_tests()
end program
