! HP equilibrium from the ceq_system stand-in, for comparison with Cantera.
! Reads eqstates.txt: n, then lines "T p X(1:ns)"; writes T_eq and X_eq.
program eqcheck
  use precision
  use parser
  use species
  use ceq_system
  implicit none
  integer :: ns, nr, i, n, ierr, lout
  real(WP) :: T, p, Teq, stats(20)
  real(WP), allocatable :: X(:), Xeq(:)
  integer :: scon(1)
  real(WP) :: lcon(1,1)
  type(sys_type), pointer :: sys
  character(len=256) :: inp
  call get_command_argument(1, inp)
  call parser_init
  call parser_parsefile(trim(inp))
  call thermo_init(ns)
  call trans_init
  call mech_init(nr)
  call species_initialize
  allocate(X(ns), Xeq(ns))
  open(10, file='eqstates.txt', action='read')
  open(11, file='pdrs_eq.txt')
  read(10, *) n
  do i = 1, n
     read(10, *) T, p, X
     call ceq_sys_init(ns, 5, 0, 0, real(spec_composition, WP), scon, lcon, alltemp_thermcoeff, lout, 1, sys, ierr)
     call ceq_state(sys, N=X, p_Pa=p, N_h=X, T_h=T, N_eq=Xeq, T_eq=Teq, stats=stats, info=ierr)
     write(11, '(i4,*(es25.16e3))') ierr, Teq, Xeq/sum(Xeq)
  end do
end program eqcheck
