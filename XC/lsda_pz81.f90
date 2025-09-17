! lsda_pz81.f90
! Program Description
! ===========================================================================
! Spin-polarized L(S)DA exchange-correlation using PZ81 correlation and
! exact (Dirac) spin scaling for exchange. Units follow ceperley_alder.f90:
! - Inputs: densities in Angstrom^(-3)
! - Outputs: energies in eV and derivatives/potentials in eV (and eV*Ang^3 where noted)
! ===========================================================================
!
! Notes:
!  - Correlation interpolation: PZ81 two-branch (unpolarized and fully
!    polarized) with f(zeta) = [ (1+z)^(4/3) + (1-z)^(4/3) - 2 ] / (2^(4/3)-2)
!  - Potentials v_c^sigma are obtained from v_c^σ = ∂(n ε_c)/∂n_σ
!    with n = n_up + n_dn, z = (n_up - n_dn)/n.
!  - Exchange is exact in LSDA: e_x = -C (n_up^(4/3) + n_dn^(4/3)) with
!    C = 3/4 (3/pi)^(1/3); v_x^σ = - (3/pi)^(1/3) n_σ^(1/3).
!
module lsda_pz81
  use constants_fireball
  implicit none
  private
  public :: lsda_pz81_xc
contains

  subroutine pz81_corr_branch(rs, pol, eps_c, deps_drs)
    ! PZ81 correlation for a given spin polarization branch
    ! pol = 0 -> unpolarized branch
    ! pol = 1 -> fully polarized branch
    implicit none
    real, intent(in) :: rs
    integer, intent(in) :: pol
    real, intent(out) :: eps_c      ! correlation energy per particle [Hartree]
    real, intent(out) :: deps_drs   ! d(eps_c)/drs [Hartree / (unit rs)]

    real :: A, B, C, D, gamma_c, beta1, beta2
    real :: den, sqrs, rsl

    ! Constants from Perdew-Zunger 1981 (PZ81)
    if (pol == 0) then
      ! unpolarized
  A = 0.0311
      B = -0.0480
      C = 0.0020
      D = -0.0116
      gamma_c = 0.1423
      beta1 = 1.0529
      beta2 = 0.3334
    else
      ! fully polarized
      A = 0.015545
      B = -0.0269
      C = 0.0007
      D = -0.0048
      gamma_c = 0.0843
      beta1 = 1.3981
      beta2 = 0.2611
    end if

    if (rs < 1.0) then
      rsl = log(rs)
      eps_c = A*rsl + B + C*rs*rsl + D*rs
      deps_drs = A/rs + C*(rsl + 1.0) + D
    else
      sqrs = sqrt(rs)
      den = 1.0 + beta1*sqrs + beta2*rs
      eps_c = - gamma_c / den
      ! d(1/den)/drs = -(den')/den^2; with eps = -gamma/den -> deps = gamma * den'/den^2
      deps_drs = gamma_c * ( (beta1/(2.0*sqrs)) + beta2 ) / (den*den)
    end if
  end subroutine pz81_corr_branch

  subroutine lsda_pz81_xc(rho_up_in, rho_dn_in, epsxc, vxc_up, vxc_dn, deps_drho, deps_dzeta)
    ! Spin-polarized LSDA XC using Dirac exchange and PZ81 correlation with
    ! spin interpolation. Matches ceperley_alder.f90 units.
    implicit none
    real, intent(in)  :: rho_up_in     ! [Ang^-3]
    real, intent(in)  :: rho_dn_in     ! [Ang^-3]
    real, intent(out) :: epsxc         ! per-particle XC energy [eV]
    real, intent(out) :: vxc_up        ! XC potential for spin up [eV]
    real, intent(out) :: vxc_dn        ! XC potential for spin down [eV]
    real, intent(out) :: deps_drho     ! d(eps_c)/d(n) at fixed zeta [eV*Ang^3]
    real, intent(out) :: deps_dzeta    ! d(eps_c)/d(zeta) at fixed n [eV]

    ! locals (atomic units unless noted)
    real :: tol, n_up_A3, n_dn_A3, n_A3
    real :: n_up, n_dn, n, zeta, zclamp
    real :: rs, depsc_drs_0, depsc_drs_1
    real :: epsc0, epsc1, depsc_dn, depsc_dz
    real :: two43, fz, dfz_dz
    real :: pi, Cx4_3, Cx_v
    real :: ex_vol, vx_up, vx_dn
    real :: epsx, ec, ex

    tol = 1.0e-12
    n_up_A3 = max(rho_up_in, 0.0)
    n_dn_A3 = max(rho_dn_in, 0.0)
    n_A3    = n_up_A3 + n_dn_A3

    if (n_A3 <= tol) then
      epsxc     = 0.0
      vxc_up    = 0.0
      vxc_dn    = 0.0
      deps_drho = 0.0
      deps_dzeta= 0.0
      return
    end if

    ! Convert to atomic units (bohr^-3)
    n_up = n_up_A3 * abohr**3
    n_dn = n_dn_A3 * abohr**3
    n    = n_up + n_dn

    ! Spin polarization and clamp to [-1,1]
    zeta = (n_up - n_dn) / n
  zclamp = max(-1.0, min(1.0, zeta))

    ! Wigner-Seitz radius rs (a.u.)
  rs = 0.62035049 / n**(1.0/3.0)

    ! PZ81 correlation, unpol (0) and full pol (1)
    call pz81_corr_branch(rs, 0, epsc0, depsc_drs_0)
    call pz81_corr_branch(rs, 1, epsc1, depsc_drs_1)

    ! Interpolation factor f(zeta)
  two43 = 2.0**(4.0/3.0)
  fz = ( (1.0+zclamp)**(4.0/3.0) + (1.0-zclamp)**(4.0/3.0) - 2.0 ) / (two43 - 2.0)
  dfz_dz = (4.0/3.0) * ( (1.0+zclamp)**(1.0/3.0) - (1.0-zclamp)**(1.0/3.0) ) / (two43 - 2.0)

    ! Correlation energy per particle and derivatives
    ec = epsc0 + fz*(epsc1 - epsc0)
    ! d ec / d rs at fixed zeta
    ! ec_rs = epsc0' + fz*(epsc1' - epsc0')
    ! then d ec / d n = -(rs/(3n)) * ec_rs
  depsc_dn = - (rs/(3.0*n)) * (depsc_drs_0 + fz*(depsc_drs_1 - depsc_drs_0))
    ! d ec / d zeta at fixed n
    depsc_dz = dfz_dz * (epsc1 - epsc0)

    ! Exchange: exact LSDA (atomic units)
  pi = 4.0*atan(1.0)
  Cx4_3 = 0.75 * (3.0/pi)**(1.0/3.0)  ! coefficient for energy per volume
  Cx_v  = (3.0/pi)**(1.0/3.0)           ! coefficient for potential

    ! energy per volume (Hartree/bohr^3) and per particle (Hartree)
  ex_vol = - Cx4_3 * ( n_up**(4.0/3.0) + n_dn**(4.0/3.0) )
    ex = ex_vol / n
    epsx = ex

    ! Exchange potentials (Hartree)
    if (n_up > tol) then
      vx_up = - Cx_v * n_up**(1.0/3.0)
    else
      vx_up = 0.0
    end if
    if (n_dn > tol) then
      vx_dn = - Cx_v * n_dn**(1.0/3.0)
    else
      vx_dn = 0.0
    end if

    ! Correlation potentials v_c^sigma (Hartree)
    ! v_c^↑ = ec + n * d ec/d n + (1 - zeta) * d ec/d zeta
    ! v_c^↓ = ec + n * d ec/d n - (1 + zeta) * d ec/d zeta
    ! Total XC potentials
  vxc_up = (ec + n*depsc_dn + (1.0 - zclamp)*depsc_dz) + vx_up
  vxc_dn = (ec + n*depsc_dn - (1.0 + zclamp)*depsc_dz) + vx_dn

    ! Total per-particle XC energy (Hartree)
    epsxc = epsx + ec

    ! Convert to eV / eV*Ang^3
    epsxc     = epsxc * Hartree
    vxc_up    = vxc_up * Hartree
    vxc_dn    = vxc_dn * Hartree
    deps_drho = (depsc_dn * Hartree) * abohr**3   ! d ec / d n in [eV * Ang^3]
    deps_dzeta= depsc_dz * Hartree

  end subroutine lsda_pz81_xc

end module lsda_pz81
