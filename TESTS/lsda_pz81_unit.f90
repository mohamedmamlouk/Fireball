program lsda_pz81_unit
  use lsda_pz81
  use constants_fireball
  implicit none

  ! Tolerances (Hartree units unless noted)
  real, parameter :: tol_ec_lda = 5.0e-4
  real, parameter :: tol_vc_lda = 2.0e-3
  real, parameter :: tol_cont   = 5.0e-4
  real, parameter :: rel_step   = 5.0e-4
  real, parameter :: tol_dedn   = 1.0e-3
  real, parameter :: tol_dedz   = 1.0e-4

  integer :: nfail
  real :: rs_list(6)
  rs_list = (/ 0.1, 0.5, 1.0, 2.0, 5.0, 10.0 /)
  nfail = 0

  print *, '==== Tests LSDA-PZ81 ===='
  call test1_reproduce_lda(nfail, rs_list)
  call test2_spin_bounds(nfail, rs_list)
  call test3_pivot_continuity(nfail)
  call test4_finite_differences(nfail)
  call test5_interp_properties(nfail)
  call test6_spin_potentials(nfail)
  call test7_nm_derivs(nfail)

  if (nfail == 0) then
     print *, 'ALL TESTS PASSED'
  else
     print *, 'FAILED TESTS =', nfail
  end if

contains

  subroutine rs_to_dens_a3(rs, n_a3)
    real, intent(in) :: rs
    real, intent(out):: n_a3
    real :: n_au
    n_au = (0.62035049/rs)**3
    n_a3 = n_au / (abohr**3)
  end subroutine rs_to_dens_a3

  subroutine dirac_exchange_unpol(n_a3, epsx_ha, vx_ha)
    real, intent(in) :: n_a3
    real, intent(out):: epsx_ha, vx_ha
    real :: n_au, pi_loc
    n_au = n_a3 * abohr**3
    pi_loc = 4.0*atan(1.0)
    epsx_ha = - 0.75 * (3.0/pi_loc)**(1.0/3.0) * (n_au**(1.0/3.0))
    vx_ha   = (4.0/3.0) * epsx_ha
  end subroutine dirac_exchange_unpol

  subroutine dirac_exchange_lsda(n_up_a3, n_dn_a3, epsx_ha, vxu_ha, vxd_ha)
    real, intent(in) :: n_up_a3, n_dn_a3
    real, intent(out):: epsx_ha, vxu_ha, vxd_ha
    real :: n_up, n_dn, n, pi_loc, Cx4_3, Cx_v
    n_up = n_up_a3 * abohr**3
    n_dn = n_dn_a3 * abohr**3
    n = n_up + n_dn
    pi_loc = 4.0*atan(1.0)
    Cx4_3 = 0.75 * (3.0/pi_loc)**(1.0/3.0)
    Cx_v  = (3.0/pi_loc)**(1.0/3.0)
    if (n > 0.0) then
      epsx_ha = - Cx4_3 * ( n_up**(4.0/3.0) + n_dn**(4.0/3.0) ) / n
    else
      epsx_ha = 0.0
    end if
    vxu_ha = - Cx_v * merge(n_up**(1.0/3.0), 0.0, n_up > 0.0)
    vxd_ha = - Cx_v * merge(n_dn**(1.0/3.0), 0.0, n_dn > 0.0)
  end subroutine dirac_exchange_lsda

  subroutine pz81_branch(rs, pol, epsc_ha, deps_drs_ha)
    real, intent(in) :: rs; integer, intent(in) :: pol
    real, intent(out):: epsc_ha, deps_drs_ha
    real :: A,B,C,D,gamma,b1,b2, den, sqrs, rsl
    if (pol==0) then
      A=0.031091; B=-0.0480; C=0.0020; D=-0.0116; gamma=0.1423; b1=1.0529; b2=0.3334
    else
      A=0.015545; B=-0.0269; C=0.0007; D=-0.0048; gamma=0.0843; b1=1.3981; b2=0.2611
    end if
    if (rs < 1.0) then
      rsl = log(rs)
      epsc_ha = A*rsl + B + C*rs*rsl + D*rs
      deps_drs_ha = A/rs + C*(rsl + 1.0) + D
    else
      sqrs = sqrt(rs); den = 1.0 + b1*sqrs + b2*rs
      epsc_ha = - gamma/den
      deps_drs_ha = gamma * ( (b1/(2.0*sqrs)) + b2 ) / (den*den)
    end if
  end subroutine pz81_branch

  subroutine get_ec_vc_lsda(n_a3, zeta, ec_ha, vc_avg_ha, deps_dn_eVa3, deps_dz_ha)
    real, intent(in) :: n_a3, zeta
    real, intent(out):: ec_ha, vc_avg_ha, deps_dn_eVa3, deps_dz_ha
    real :: nup_a3, ndn_a3, epsxc_eV, vxu_eV, vxd_eV, deps_dn_eVa3_loc, deps_dz_eV
    real :: ex_ha, vxu_ha, vxd_ha
    nup_a3 = 0.5*n_a3*(1.0+zeta); ndn_a3 = 0.5*n_a3*(1.0-zeta)
    call lsda_pz81_xc(nup_a3, ndn_a3, epsxc_eV, vxu_eV, vxd_eV, deps_dn_eVa3_loc, deps_dz_eV)
    call dirac_exchange_lsda(nup_a3, ndn_a3, ex_ha, vxu_ha, vxd_ha)
    ec_ha = (epsxc_eV/Hartree) - ex_ha
    vc_avg_ha = 0.5*((vxu_eV+vxd_eV)/Hartree) - 0.5*(vxu_ha+vxd_ha)
    deps_dn_eVa3 = deps_dn_eVa3_loc
    deps_dz_ha   = (deps_dz_eV / Hartree)
  end subroutine get_ec_vc_lsda

  subroutine test1_reproduce_lda(nfail, rs_list)
    integer, intent(inout) :: nfail
    real, intent(in) :: rs_list(6)
    integer :: i
    real :: rs, n_a3, epsxc_eV, vxc_eV, dmuxc, dexc
    real :: epsx_ha, vx_ha, ec_lsda_ha, vc_lsda_ha, ec_lda_ha, vc_lda_ha
    real :: diff_ec, diff_vc, d_dn, d_dz
    print *, 'Test 1: Reproduction LDA (zeta=0)'
    print *, '  rs    |  |ec_LSDA-ec_LDA| (Ha) |vc_LSDA-vc_LDA| (Ha)  status'
    print *, '-----------------------------------------------------------'
    do i=1,6
      rs = rs_list(i); call rs_to_dens_a3(rs, n_a3)
      call get_ec_vc_lsda(n_a3, 0.0, ec_lsda_ha, vc_lsda_ha, d_dn, d_dz)
      call ceperley_alder(n_a3, epsxc_eV, vxc_eV, dmuxc, dexc)
      call dirac_exchange_unpol(n_a3, epsx_ha, vx_ha)
      ec_lda_ha = (epsxc_eV/Hartree) - epsx_ha
      vc_lda_ha = (vxc_eV/Hartree) - vx_ha
      diff_ec = abs(ec_lsda_ha - ec_lda_ha)
      diff_vc = abs(vc_lsda_ha - vc_lda_ha)
      if (diff_ec > tol_ec_lda .or. diff_vc > tol_vc_lda) then
        nfail = nfail + 1
        write(*,'(f6.3,2x,2e16.6,2x,a)') rs, diff_ec, diff_vc, 'FAIL'
      else
        write(*,'(f6.3,2x,2e16.6,2x,a)') rs, diff_ec, diff_vc, 'pass'
      end if
    end do
  end subroutine test1_reproduce_lda

  subroutine test2_spin_bounds(nfail, rs_list)
    integer, intent(inout) :: nfail
    real, intent(in) :: rs_list(6)
    integer :: i
    real :: rs, n_a3, ec1_ha, de1_drs_ha
    real :: ec_lsda_ha_z1, ec_lsda_ha_z0, vc_dummy, d_dn, d_dz
    print *, 'Test 2: Bornes en spin (zeta=1)'
    print *, '  rs    |  |Ec_LSDA(z=1)-Ec^1| (Ha)  thresh    |dEc/dz|_0 (Ha)   thresh   status'
    print *, '--------------------------------------------------------------------------'
    do i=1,6
      rs = rs_list(i); call rs_to_dens_a3(rs, n_a3)
      call pz81_branch(rs, 1, ec1_ha, de1_drs_ha)
      call get_ec_vc_lsda(n_a3, 1.0, ec_lsda_ha_z1, vc_dummy, d_dn, d_dz)
      call get_ec_vc_lsda(n_a3, 0.0, ec_lsda_ha_z0, vc_dummy, d_dn, d_dz)
      if (abs(ec_lsda_ha_z1 - ec1_ha) > 5.0e-4 .or. abs(d_dz) > 1.0e-6) then
        nfail = nfail + 1
        write(*,'(f6.3,2x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') rs, &
             abs(ec_lsda_ha_z1 - ec1_ha), 5.0e-4, abs(d_dz), 1.0e-6, 'FAIL'
      else
        write(*,'(f6.3,2x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') rs, &
             abs(ec_lsda_ha_z1 - ec1_ha), 5.0e-4, abs(d_dz), 1.0e-6, 'pass'
      end if
    end do
  end subroutine test2_spin_bounds

  subroutine test3_pivot_continuity(nfail)
    integer, intent(inout) :: nfail
    real :: rs_minus, rs_plus, n_a3_minus, n_a3_plus
    real :: ec0m, ec0p, ec1m, ec1p, d0m, d0p, d1m, d1p
    real :: n_au_m, n_au_p, dec_dn_eVa3, dz_dummy
    real :: dec_drs_from_dn_m, dec_drs_from_dn_p
    rs_minus = 1.0 - 1.0e-6; rs_plus = 1.0 + 1.0e-6
    print *, 'Test 3: Continuite pivot rs=1 (ec et dec/drs)'
    print *, '  branch |   |ec(1-)-ec(1+)| (Ha)  thresh   |dec/drs(1-)-dec/drs(1+)| (Ha)  thresh  status'
    print *, '---------------------------------------------------------------------------------------'
    call rs_to_dens_a3(rs_minus, n_a3_minus); call rs_to_dens_a3(rs_plus, n_a3_plus)
    call get_ec_vc_lsda(n_a3_minus, 0.0, ec0m, d0m, dec_dn_eVa3, dz_dummy); n_au_m = n_a3_minus * abohr**3
    dec_drs_from_dn_m = - (3.0*n_au_m/rs_minus) * ((dec_dn_eVa3/Hartree)/(abohr**3))
    call get_ec_vc_lsda(n_a3_plus, 0.0, ec0p, d0p, dec_dn_eVa3, dz_dummy); n_au_p = n_a3_plus * abohr**3
    dec_drs_from_dn_p = - (3.0*n_au_p/rs_plus) * ((dec_dn_eVa3/Hartree)/(abohr**3))
    if (abs(ec0m-ec0p) > tol_cont .or. abs(dec_drs_from_dn_m-dec_drs_from_dn_p) > tol_cont) then
      nfail = nfail + 1
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' p=0', &
           abs(ec0m-ec0p), tol_cont, abs(dec_drs_from_dn_m-dec_drs_from_dn_p), tol_cont, 'FAIL'
    else
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' p=0', &
           abs(ec0m-ec0p), tol_cont, abs(dec_drs_from_dn_m-dec_drs_from_dn_p), tol_cont, 'pass'
    end if
    call get_ec_vc_lsda(n_a3_minus, 1.0, ec1m, d1m, dec_dn_eVa3, dz_dummy)
    dec_drs_from_dn_m = - (3.0*n_au_m/rs_minus) * ((dec_dn_eVa3/Hartree)/(abohr**3))
    call get_ec_vc_lsda(n_a3_plus, 1.0, ec1p, d1p, dec_dn_eVa3, dz_dummy)
    dec_drs_from_dn_p = - (3.0*n_au_p/rs_plus) * ((dec_dn_eVa3/Hartree)/(abohr**3))
    if (abs(ec1m-ec1p) > tol_cont .or. abs(dec_drs_from_dn_m-dec_drs_from_dn_p) > tol_cont) then
      nfail = nfail + 1
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' p=1', &
           abs(ec1m-ec1p), tol_cont, abs(dec_drs_from_dn_m-dec_drs_from_dn_p), tol_cont, 'FAIL'
    else
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' p=1', &
           abs(ec1m-ec1p), tol_cont, abs(dec_drs_from_dn_m-dec_drs_from_dn_p), tol_cont, 'pass'
    end if
  end subroutine test3_pivot_continuity

  subroutine test4_finite_differences(nfail)
    integer, intent(inout) :: nfail
  real :: rs, n_a3, z, eps_dn_eVa3, deps_dz_ha, ec_ha, vc_avg_ha
  real :: n_a3_p, n_a3_m, z_p, z_m, ec_p, ec_m, num_dn_eVa3, num_dz_ha
  real :: n_a3_pp, n_a3_mm, ec_pp, ec_mm ! for 5-point stencil d/dn
  real :: z_pp, z_mm, ec_z_pp, ec_z_mm   ! for 5-point stencil d/dz
    print *, 'Test 4: Derivees (diff finies)'
    print *, '  metric              |  numeric          analytic         |diff|        thresh   status'
    print *, '------------------------------------------------------------------------------------------'
    rs = 2.0; call rs_to_dens_a3(rs, n_a3)
  ! 5-point stencil for dEc/dn: f'(x) ≈ ( -f(x+2h) + 8 f(x+h) - 8 f(x-h) + f(x-2h) ) / (12 h )
  n_a3_p  = n_a3*(1.0 + rel_step)
  n_a3_m  = n_a3*(1.0 - rel_step)
  n_a3_pp = n_a3*(1.0 + 2.0*rel_step)
  n_a3_mm = n_a3*(1.0 - 2.0*rel_step)
  call get_ec_vc_lsda(n_a3_pp, 0.3, ec_pp, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3_p , 0.3, ec_p , vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3_m , 0.3, ec_m , vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3_mm, 0.3, ec_mm, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  num_dn_eVa3 = ( (-ec_pp + 8.0*ec_p - 8.0*ec_m + ec_mm) * Hartree ) / (12.0 * (n_a3_p - n_a3) )
    call get_ec_vc_lsda(n_a3, 0.3, ec_ha, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
    if (abs(num_dn_eVa3 - eps_dn_eVa3) > tol_dedn) then
      nfail = nfail + 1
   write(*,'(a,1x,e10.3,1x,e10.3,1x,e10.3,1x,e8.1,2x,a)') ' dEc/dn', &
     num_dn_eVa3, eps_dn_eVa3, &
     abs(num_dn_eVa3-eps_dn_eVa3), tol_dedn, 'FAIL'
    else
   write(*,'(a,1x,e10.3,1x,e10.3,1x,e10.3,1x,e8.1,2x,a)') ' dEc/dn', &
     num_dn_eVa3, eps_dn_eVa3, &
     abs(num_dn_eVa3-eps_dn_eVa3), tol_dedn, 'pass'
    end if
  ! 5-point stencil for dEc/dz at fixed n
  z = 0.3
  z_p  = min(1.0, z + rel_step)
  z_m  = max(-1.0, z - rel_step)
  z_pp = min(1.0, z + 2.0*rel_step)
  z_mm = max(-1.0, z - 2.0*rel_step)
  call get_ec_vc_lsda(n_a3, z_pp, ec_z_pp, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3, z_p , ec_p   , vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3, z_m , ec_m   , vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  call get_ec_vc_lsda(n_a3, z_mm, ec_z_mm, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
  num_dz_ha = (-ec_z_pp + 8.0*ec_p - 8.0*ec_m + ec_z_mm) / (12.0 * (z_p - z))
    call get_ec_vc_lsda(n_a3, z, ec_ha, vc_avg_ha, eps_dn_eVa3, deps_dz_ha)
    if (abs(num_dz_ha - deps_dz_ha) > tol_dedz) then
      nfail = nfail + 1
   write(*,'(a,1x,e10.3,1x,e10.3,1x,e10.3,1x,e8.1,2x,a)') ' dEc/dz', &
     num_dz_ha, deps_dz_ha, &
     abs(num_dz_ha-deps_dz_ha), tol_dedz, 'FAIL'
    else
   write(*,'(a,1x,e10.3,1x,e10.3,1x,e10.3,1x,e8.1,2x,a)') ' dEc/dz', &
     num_dz_ha, deps_dz_ha, &
     abs(num_dz_ha-deps_dz_ha), tol_dedz, 'pass'
    end if
  end subroutine test4_finite_differences

  real function f_interp(z)
    real, intent(in) :: z
    real :: two43
    two43 = 2.0**(4.0/3.0)
    f_interp = ((1.0+z)**(4.0/3.0) + (1.0-z)**(4.0/3.0) - 2.0)/(two43 - 2.0)
  end function f_interp

  subroutine test5_interp_properties(nfail)
    integer, intent(inout) :: nfail
    real :: rs, n_a3, ec0, ec05, ec09, vtmp, dtmp1, dtmp2
    print *, 'Test 5: f(z) et monotonicite ec(rs;z)'
    print *, '  check                         value/sequence                      status'
    print *, '--------------------------------------------------------------------------'
    if (abs(f_interp(0.0)) > 1.0e-12) nfail = nfail + 1
    if (abs(f_interp(1.0) - 1.0) > 1.0e-12) nfail = nfail + 1
    if (abs(f_interp(0.3) - f_interp(-0.3)) > 1.0e-12) nfail = nfail + 1
    rs = 2.0; call rs_to_dens_a3(rs, n_a3)
    call get_ec_vc_lsda(n_a3, 0.0, ec0 , vtmp, dtmp1, dtmp2)
    call get_ec_vc_lsda(n_a3, 0.5, ec05, vtmp, dtmp1, dtmp2)
    call get_ec_vc_lsda(n_a3, 0.9, ec09, vtmp, dtmp1, dtmp2)
    if (.not.(ec0 <= ec05 + 2.0e-3 .and. ec05 <= ec09 + 2.0e-3)) then
      nfail = nfail + 1
      write(*,'(a,1x,e11.4,1x,e11.4,1x,e11.4,2x,a)') ' ec(z) sequence:', ec0, ec05, ec09, 'FAIL'
    else
      write(*,'(a,1x,e11.4,1x,e11.4,1x,e11.4,2x,a)') ' ec(z) sequence:', ec0, ec05, ec09, 'pass'
    end if
  end subroutine test5_interp_properties

  subroutine test6_spin_potentials(nfail)
    integer, intent(inout) :: nfail
    real :: rs, n_a3, z, epsxc_eV, vxu_eV, vxd_eV, deps_dn_eVa3, deps_dz_eV
    real :: ec_ha, ex_ha, vxu_ha, vxd_ha, n_au, Vxc, Bxc, Vxc_pred, Bxc_pred
    print *, 'Test 6: Potentiels spin (identites Vxc/Bxc)'
    print *, '  case |  |Vxc-Vxc_pred| (Ha)  thresh   |Bxc-Bxc_pred| (Ha)  thresh   status'
    print *, '--------------------------------------------------------------------------'
    rs = 2.0; call rs_to_dens_a3(rs, n_a3)
    z = 0.0
    call lsda_pz81_xc(0.5*n_a3*(1.0+z), 0.5*n_a3*(1.0-z), epsxc_eV, vxu_eV, vxd_eV, deps_dn_eVa3, deps_dz_eV)
    call dirac_exchange_lsda(0.5*n_a3*(1.0+z), 0.5*n_a3*(1.0-z), ex_ha, vxu_ha, vxd_ha)
    n_au = n_a3 * abohr**3
    Vxc_pred = ((epsxc_eV/Hartree) - ex_ha) + n_au * ((deps_dn_eVa3/Hartree)/(abohr**3)) + 0.5*(vxu_ha+vxd_ha)
    if (abs((vxu_eV/Hartree) - Vxc_pred) > 1.0e-6 .or. abs((vxd_eV/Hartree) - Vxc_pred) > 1.0e-6) then
      nfail = nfail + 1
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' z=0', &
           abs((vxu_eV/Hartree)-Vxc_pred), 1.0e-6, 0.0, 1.0e-6, 'FAIL'
    else
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' z=0', &
           abs((vxu_eV/Hartree)-Vxc_pred), 1.0e-6, 0.0, 1.0e-6, 'pass'
    end if
    z = 0.4
    call lsda_pz81_xc(0.5*n_a3*(1.0+z), 0.5*n_a3*(1.0-z), epsxc_eV, vxu_eV, vxd_eV, deps_dn_eVa3, deps_dz_eV)
    Vxc = 0.5*((vxu_eV+vxd_eV)/Hartree); Bxc = 0.5*((vxu_eV-vxd_eV)/Hartree)
    call dirac_exchange_lsda(0.5*n_a3*(1.0+z), 0.5*n_a3*(1.0-z), ex_ha, vxu_ha, vxd_ha)
  Vxc_pred = ((epsxc_eV/Hartree) - ex_ha) &
     + n_au * ((deps_dn_eVa3/Hartree)/(abohr**3)) &
     - z*(deps_dz_eV/Hartree) &
     + 0.5*(vxu_ha+vxd_ha)
    Bxc_pred = (deps_dz_eV/Hartree) + 0.5*(vxu_ha - vxd_ha)
    if (abs(Vxc - Vxc_pred) > 1.0e-6 .or. abs(Bxc - Bxc_pred) > 1.0e-6) then
      nfail = nfail + 1
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' z=0.4', &
           abs(Vxc-Vxc_pred), 1.0e-6, abs(Bxc-Bxc_pred), 1.0e-6, 'FAIL'
    else
      write(*,'(a,1x,e12.4,2x,1p,e9.2,2x,e12.4,2x,1p,e9.2,2x,a)') ' z=0.4', &
           abs(Vxc-Vxc_pred), 1.0e-6, abs(Bxc-Bxc_pred), 1.0e-6, 'pass'
    end if
  end subroutine test6_spin_potentials

  subroutine test7_nm_derivs(nfail)
    integer, intent(inout) :: nfail
    real :: rs, n_a3, m_a3, eps_eV, vxu_eV, vxd_eV
    real :: dVdn_u, dVdn_d, dVdm_u, dVdm_d
    real :: vxu_p, vxd_p, vxu_m, vxd_m, eps_d, dum1, dum2
    real :: hn, hm, n_p, n_m, m_p, m_m
    real :: tol_der
    tol_der = 1.0e-4  ! eV*Ang^3
    print *, 'Test 7: Derivees vxc en (n,m) et symetries'
    print *, '  case | checks                                             status'
    print *, '----------------------------------------------------------------------'

    ! Case A: paramagnetic (m=0) — symmetry: v↑=v↓, dVdn↑=dVdn↓, dVdm↑= - dVdm↓
    rs = 2.0; call rs_to_dens_a3(rs, n_a3)
    m_a3 = 0.0
    call lsda_pz81_xc_nm_wderivs(n_a3, m_a3, eps_eV, vxu_eV, vxd_eV, dVdn_u, dVdn_d, dVdm_u, dVdm_d)
    if (abs(vxu_eV - vxd_eV) > 1.0e-8 .or. &
        abs(dVdn_u - dVdn_d) > tol_der .or. &
        abs(dVdm_u + dVdm_d) > tol_der) then
      nfail = nfail + 1
      write(*,'(a,1x,a)') '  m=0  | v↑≈v↓, dVdn↑≈dVdn↓, dVdm↑≈-dVdm↓ :', 'FAIL'
    else
      write(*,'(a,1x,a)') '  m=0  | v↑≈v↓, dVdn↑≈dVdn↓, dVdm↑≈-dVdm↓ :', 'pass'
    end if

    ! Linearization check in m near 0: vxc_up(n, +hm) ≈ vxc_up + dVdm_u*hm
    hm = max(5.0e-4*n_a3, 1.0e-6)
    m_p = min(hm, n_a3)  ! ensure |m|<=n
    call lsda_pz81_xc_nm(n_a3, m_p, eps_d, vxu_p, vxd_p, dum1, dum2)
    if (abs( (vxu_p - (vxu_eV + dVdm_u*m_p)) ) > 5.0e-5) then
      nfail = nfail + 1
      write(*,'(a,1x,a)') '  m=0  | linearization in m for v↑:', 'FAIL'
    else
      write(*,'(a,1x,a)') '  m=0  | linearization in m for v↑:', 'pass'
    end if

    ! Case B: finite magnetization m = 0.3 n — numeric consistency for dV/dn and dV/dm
    m_a3 = 0.3*n_a3
    call lsda_pz81_xc_nm_wderivs(n_a3, m_a3, eps_eV, vxu_eV, vxd_eV, dVdn_u, dVdn_d, dVdm_u, dVdm_d)
    hn = max(5.0e-4*n_a3, 1.0e-6)
    n_p = n_a3 + hn; n_m = max(n_a3 - hn, 0.0)
    call lsda_pz81_xc_nm(n_p, m_a3, eps_d, vxu_p, vxd_p, dum1, dum2)
    call lsda_pz81_xc_nm(n_m, m_a3, eps_d, vxu_m, vxd_m, dum1, dum2)
    if (abs( ((vxu_p - vxu_m)/(2.0*hn)) - dVdn_u ) > 3.0e-4 .or. &
        abs( ((vxd_p - vxd_m)/(2.0*hn)) - dVdn_d ) > 3.0e-4) then
      nfail = nfail + 1
      write(*,'(a,1x,a)') '  m=0.3n | dV/dn numeric consistency (↑,↓):', 'FAIL'
    else
      write(*,'(a,1x,a)') '  m=0.3n | dV/dn numeric consistency (↑,↓):', 'pass'
    end if
    hm = max(5.0e-4*max(n_a3,abs(m_a3)), 1.0e-6)
    m_p = min(m_a3 + hm, n_a3); m_m = max(m_a3 - hm, -n_a3)
    call lsda_pz81_xc_nm(n_a3, m_p, eps_d, vxu_p, vxd_p, dum1, dum2)
    call lsda_pz81_xc_nm(n_a3, m_m, eps_d, vxu_m, vxd_m, dum1, dum2)
    if (abs( ((vxu_p - vxu_m)/(2.0*hm)) - dVdm_u ) > 3.0e-4 .or. &
        abs( ((vxd_p - vxd_m)/(2.0*hm)) - dVdm_d ) > 3.0e-4) then
      nfail = nfail + 1
      write(*,'(a,1x,a)') '  m=0.3n | dV/dm numeric consistency (↑,↓):', 'FAIL'
    else
      write(*,'(a,1x,a)') '  m=0.3n | dV/dm numeric consistency (↑,↓):', 'pass'
    end if
  end subroutine test7_nm_derivs

end program lsda_pz81_unit
