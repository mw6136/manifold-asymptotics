! Net molar production rates from PDRs' chemistry routines for given (T, C),
! to compare a converted mechanism with Cantera.  Reads states.txt:
!   nstate
!   T  C(1:ns)        [K, mol/cm3]
! writes pdrs_rates.txt: wdot(1:ns) [mol/cm3/s], one state per line, and
! pdrs_thermo.txt: h_k/(RT), cp_k/R, s_k/R at each T for every species.
program ratecheck
  use precision
  use constants
  use parser
  use species
  use reaction
  implicit none
  integer :: ns, nr, i, j, k, nstate
  real(WP) :: T, h, cp, s, Wmol
  real(WP), allocatable :: C(:), wf(:), wb(:), wnet(:)
  character(len=256) :: inp

  call get_command_argument(1, inp)
  call parser_init
  call parser_parsefile(trim(inp))
  call thermo_init(ns)
  call trans_init
  call mech_init(nr)
  call species_initialize
  call reaction_initialize
  allocate(C(ns), wf(nr), wb(nr), wnet(ns))
  open(10, file='states.txt', action='read')
  open(11, file='pdrs_rates.txt')
  open(12, file='pdrs_thermo.txt')
  read(10, *) nstate
  do i = 1, nstate
     read(10, *) T, C
     do k = 1, nr
        call reaction_computereactionrate(k, wf(k), C, T)
        call reaction_computebackreactionrate(k, wb(k), C, T)
     end do
     do j = 1, ns
        wnet(j) = 0.0_WP
        do k = 1, nr
           wnet(j) = wnet(j) + (nu_b(k, j) - nu_f(k, j))*(wf(k) - wb(k))
        end do
     end do
     write(11, "(*(es25.16e3))") wnet
     do j = 1, ns
        call species_computeenthalpy(j, T, h)
        call species_computeheatcapacity(j, T, cp)
        call species_computeentropy(j, T, s)
        call species_computemolarmass(j, Wmol)
        write(12, '(*(es25.16e3))') T, h*Wmol/(R*T), cp*Wmol/R, s*Wmol/R
     end do
  end do
  close(10); close(11); close(12)
  print '(a,i0,a,i0,a,i0,a)', 'ratecheck: ', ns, ' species, ', nr, ' reactions, ', nstate, ' states'
end program ratecheck
