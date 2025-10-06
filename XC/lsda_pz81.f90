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
  public :: lsda_pz81_xc_nm
  public :: lsda_pz81_xc_nm_wderivs
  ! Define double precision kind for internal high-accuracy calculations
  integer, parameter :: dp = kind(1.0d0)
contains

  subroutine pz81_corr_branch(rs, pol, eps_c, deps_drs)
    ! PZ81 correlation for a given spin polarization branch
    ! pol = 0 -> unpolarized branch
    ! pol = 1 -> fully polarized branch
    implicit none
  ! Use double precision for arguments to avoid kind mismatch with callers
  real(dp), intent(in) :: rs
  integer, intent(in) :: pol
  real(dp), intent(out) :: eps_c      ! correlation energy per particle [Hartree]
  real(dp), intent(out) :: deps_drs   ! d(eps_c)/drs [Hartree / (unit rs)]

    ! Internal double precision versions
  real(dp) :: A8, B8, C8, D8, gamma_c8, beta1_8, beta2_8
  real(dp) :: den8, sqrs8, rsl8
  real(dp) :: eps_c8, deps_drs8

    ! Constants from Perdew-Zunger 1981 (PZ81)
    if (pol == 0) then
      ! unpolarized
      A8 = 0.0311d0
      B8 = -0.0480d0
      C8 = 0.0020d0
      D8 = -0.0116d0
      gamma_c8 = 0.1423d0
      beta1_8 = 1.0529d0
      beta2_8 = 0.3334d0
    else
      ! fully polarized
      A8 = 0.015545d0
      B8 = -0.0269d0
      C8 = 0.0007d0
      D8 = -0.0048d0
      gamma_c8 = 0.0843d0
      beta1_8 = 1.3981d0
      beta2_8 = 0.2611d0
    end if

    if (rs < 1.0d0) then
      rsl8 = log(rs)
      eps_c8 = A8*rsl8 + B8 + C8*rs*rsl8 + D8*rs
      deps_drs8 = A8/rs + C8*(rsl8 + 1.0d0) + D8
    else
  sqrs8 = sqrt(rs)
  den8 = 1.0d0 + beta1_8*sqrs8 + beta2_8*rs
      eps_c8 = - gamma_c8 / den8
      ! d(1/den)/drs = -(den')/den^2; with eps = -gamma/den -> deps = gamma * den'/den^2
      deps_drs8 = gamma_c8 * ( (beta1_8/(2.0d0*sqrs8)) + beta2_8 ) / (den8*den8)
    end if

    ! Assign double precision results to outputs
    eps_c   = eps_c8
    deps_drs= deps_drs8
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
  ! Internal double precision working variables
  real(dp) :: n_up, n_dn, n, zeta, zclamp
  real(dp) :: rs, depsc_drs_0, depsc_drs_1
  real(dp) :: epsc0, epsc1, depsc_dn, depsc_dz
  real(dp) :: dec_dn0, dec_dn1
  real(dp) :: two43, fz, dfz_dz
  real(dp) :: pi, Cx4_3, Cx_v
  real(dp) :: ex_vol, vx_up, vx_dn
  real(dp) :: epsx, ec, ex

  tol = 1.0d-12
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
  n_up = dble(n_up_A3) * dble(abohr)**3
  n_dn = dble(n_dn_A3) * dble(abohr)**3
    n    = n_up + n_dn

    ! Spin polarization and clamp to [-1,1]
    zeta = (n_up - n_dn) / n
  zclamp = max(-1.0d0, min(1.0d0, zeta))

    ! Wigner-Seitz radius rs (a.u.)
  rs = 0.6203504900000000d0 / n**(1.0d0/3.0d0)

    ! PZ81 correlation, unpol (0) and full pol (1)
  call pz81_corr_branch(rs, 0, epsc0, depsc_drs_0)
  call pz81_corr_branch(rs, 1, epsc1, depsc_drs_1)

    ! Interpolation factor f(zeta)
  two43 = 2.0d0**(4.0d0/3.0d0)
  fz = ( (1.0d0+zclamp)**(4.0d0/3.0d0) + (1.0d0-zclamp)**(4.0d0/3.0d0) - 2.0d0 ) / (two43 - 2.0d0)
  dfz_dz = (4.0d0/3.0d0) * ( (1.0d0+zclamp)**(1.0d0/3.0d0) - (1.0d0-zclamp)**(1.0d0/3.0d0) ) / (two43 - 2.0d0)

    ! Correlation energy per particle and derivatives
    ec = epsc0 + fz*(epsc1 - epsc0)
    ! d ec / d rs at fixed zeta
    ! ec_rs = epsc0' + fz*(epsc1' - epsc0')
    ! then d ec / d n = -(rs/(3n)) * ec_rs
  dec_dn0 = - (rs/(3.0d0*n)) * depsc_drs_0
  dec_dn1 = - (rs/(3.0d0*n)) * depsc_drs_1
  depsc_dn = (1.0d0 - fz) * dec_dn0 + fz * dec_dn1
    ! d ec / d zeta at fixed n
    depsc_dz = dfz_dz * (epsc1 - epsc0)

    ! Exchange: exact LSDA (atomic units)
  pi = 4.0d0*atan(1.0d0)
  Cx4_3 = 0.75d0 * (3.0d0/pi)**(1.0d0/3.0d0)  ! coefficient for energy per volume
  Cx_v  = (3.0d0/pi)**(1.0d0/3.0d0)           ! coefficient for potential

    ! energy per volume (Hartree/bohr^3) and per particle (Hartree)
  ex_vol = - Cx4_3 * ( n_up**(4.0d0/3.0d0) + n_dn**(4.0d0/3.0d0) )
  ex = ex_vol / n
  epsx = ex

    ! Exchange potentials (Hartree)
    if (n_up > tol) then
      vx_up = - Cx_v * n_up**(1.0d0/3.0d0)
    else
      vx_up = 0.0
    end if
    if (n_dn > tol) then
      vx_dn = - Cx_v * n_dn**(1.0d0/3.0d0)
    else
      vx_dn = 0.0
    end if

    ! Correlation potentials v_c^sigma (Hartree)
    ! v_c^↑ = ec + n * d ec/d n + (1 - zeta) * d ec/d zeta
    ! v_c^↓ = ec + n * d ec/d n - (1 + zeta) * d ec/d zeta
    ! Total XC potentials
  vxc_up = real( (ec + n*depsc_dn + (1.0d0 - zclamp)*depsc_dz) + vx_up, kind(vxc_up) )
  vxc_dn = real( (ec + n*depsc_dn - (1.0d0 + zclamp)*depsc_dz) + vx_dn, kind(vxc_dn) )

    ! Total per-particle XC energy (Hartree)
  epsxc = real(epsx + ec, kind(epsxc))

    ! Convert to eV / eV*Ang^3
  epsxc     = epsxc * Hartree
  vxc_up    = vxc_up * Hartree
  vxc_dn    = vxc_dn * Hartree
  deps_drho = real( (depsc_dn * dble(Hartree)) * dble(abohr)**3, kind(deps_drho) )   ! d ec / d n in [eV * Ang^3]
  deps_dzeta= real( depsc_dz * dble(Hartree), kind(deps_dzeta) )

  end subroutine lsda_pz81_xc

  ! ---------------------------------------------------------------------------
  ! Convenience wrapper using (n, m) variables instead of (n_up, n_dn)
  ! Inputs:
  !   n_in  : total density n = n_up + n_dn [Ang^-3]
  !   m_in  : magnetization m = n_up - n_dn [Ang^-3] (can be outside [-n,n], will clamp)
  ! Outputs identical meaning to lsda_pz81_xc; deps_drho is d(ec)/dn|zeta, deps_dzeta is d(ec)/d zeta|n
  ! This avoids divisions by small n in user code: we reconstruct spin densities locally.
  ! ---------------------------------------------------------------------------
  subroutine lsda_pz81_xc_nm(n_in, m_in, epsxc, vxc_up, vxc_dn, deps_drho, deps_dzeta)
    implicit none
  real, intent(in)  :: n_in, m_in
  real, intent(out) :: epsxc, vxc_up, vxc_dn, deps_drho, deps_dzeta
  real(dp) :: nloc, mloc
  real(dp) :: n_up_in, n_dn_in
  real(dp) :: mabs, half
  half = 0.5d0
  nloc = max(dble(n_in), 0.0d0)
  mloc = dble(m_in)
    ! Clamp magnetization physically: |m| <= n
    mabs = abs(mloc)
    if (mabs > nloc .and. nloc > 0.0) then
      mloc = sign(nloc, mloc)
    end if
    if (nloc <= 0.0d0) then
      epsxc = 0.0; vxc_up = 0.0; vxc_dn = 0.0; deps_drho = 0.0; deps_dzeta = 0.0
      return
    end if
    n_up_in = half*(nloc + mloc)
    n_dn_in = half*(nloc - mloc)
    ! Numerical safety: enforce non-negative after rounding
  if (n_up_in < 0.0d0) n_up_in = 0.0d0
  if (n_dn_in < 0.0d0) n_dn_in = 0.0d0
  call lsda_pz81_xc(real(n_up_in), real(n_dn_in), epsxc, vxc_up, vxc_dn, deps_drho, deps_dzeta)
  end subroutine lsda_pz81_xc_nm

  ! ---------------------------------------------------------------------------
  ! Numerical derivatives of vxc^σ with respect to n (at fixed m) and m (at fixed n)
  ! using central finite differences around (n, m).
  ! Inputs:
  !   n_in, m_in : total density and magnetization [Ang^-3]
  ! Outputs:
  !   epsxc    : per-particle XC energy at (n,m) [eV]
  !   vxc_up   : vxc^↑(n,m) [eV]
  !   vxc_dn   : vxc^↓(n,m) [eV]
  !   dVdn_up  : (∂ vxc^↑ / ∂ n)|_m at (n,m) [eV * Ang^3]
  !   dVdn_dn  : (∂ vxc^↓ / ∂ n)|_m at (n,m) [eV * Ang^3]
  !   dVdm_up  : (∂ vxc^↑ / ∂ m)|_n at (n,m) [eV * Ang^3]
  !   dVdm_dn  : (∂ vxc^↓ / ∂ m)|_n at (n,m) [eV * Ang^3]
  ! Notes:
  !   - Steps are chosen adaptively to stay within the physical region |m| <= n and n>=0.
  !   - Use for evaluating derivatives at pair-averaged (n̄, m̄) passed in by callers.
  ! ---------------------------------------------------------------------------
  subroutine lsda_pz81_xc_nm_wderivs(n_in, m_in, epsxc, vxc_up, vxc_dn, dVdn_up, dVdn_dn, dVdm_up, dVdm_dn)
    implicit none
    real, intent(in)  :: n_in, m_in
    real, intent(out) :: epsxc, vxc_up, vxc_dn
    real, intent(out) :: dVdn_up, dVdn_dn, dVdm_up, dVdm_dn
    ! locals
    real(dp) :: n0, m0, nplus, nminus, mplus, mminus
    real(dp) :: eps0, vxu0, vxd0
    real(dp) :: vxu_p, vxd_p, eps_p
    real(dp) :: vxu_m, vxd_m, eps_m
    real(dp) :: hn_try, hm_try, hn, hm, tiny
    real     :: dum1, dum2

    ! Base evaluation (also clamps to physical region internally)
    call lsda_pz81_xc_nm(n_in, m_in, epsxc, vxc_up, vxc_dn, dum1, dum2)

    ! Convert to dp for stepping logic
    n0   = max(dble(n_in), 0.0d0)
    m0   = dble(m_in)
    tiny = 1.0d-10

    ! Adaptive steps (fractional, but with absolute floor)
    hn_try = max(5.0d-4*n0, 1.0d-8)
    hm_try = max(5.0d-4*max(n0, abs(m0)), 1.0d-8)

    ! Ensure n-steps stay >= 0
    hn = hn_try
    if (n0 - hn < 0.0d0) hn = 0.5d0*n0
    if (hn <= tiny) hn = max(hn_try, 1.0d-8)

    ! Ensure m-steps keep |m±hm| <= n0; shrink if needed
    hm = hm_try
    if (abs(m0) + hm >= n0) then
      hm = max(0.5d0*(n0 - abs(m0)), 0.0d0)
    end if
    if (hm <= tiny) then
      ! If still too small (e.g., n0≈|m0| or both near 0), tie hm to 0.25*n0
      hm = 0.25d0*n0
      if (hm <= tiny) hm = 1.0d-8
      if (abs(m0) + hm >= n0) hm = max(0.5d0*(n0 - abs(m0)), 1.0d-8)
    end if

    ! Central differences for ∂/∂n|m
    nplus  = n0 + hn
    nminus = max(n0 - hn, 0.0d0)
    call lsda_pz81_xc_nm(real(nplus),  real(m0), eps_p, vxu_p, vxd_p, dum1, dum2)
    call lsda_pz81_xc_nm(real(nminus), real(m0), eps_m, vxu_m, vxd_m, dum1, dum2)
    dVdn_up = (vxu_p - vxu_m) / real(2.0d0*hn)
    dVdn_dn = (vxd_p - vxd_m) / real(2.0d0*hn)

    ! Central differences for ∂/∂m|n (cap steps to physical region via wrapper clamp)
    mplus  =  m0 + hm
    mminus =  m0 - hm
    ! Keep within |m|<=n by soft clipping inside the call; here we attempt pre-clamp
    if (abs(mplus)  > n0) mplus  = sign(n0, mplus)
    if (abs(mminus) > n0) mminus = sign(n0, mminus)
    call lsda_pz81_xc_nm(real(n0), real(mplus),  eps_p, vxu_p, vxd_p, dum1, dum2)
    call lsda_pz81_xc_nm(real(n0), real(mminus), eps_m, vxu_m, vxd_m, dum1, dum2)
    dVdm_up = (vxu_p - vxu_m) / real(2.0d0*hm)
    dVdm_dn = (vxd_p - vxd_m) / real(2.0d0*hm)

  end subroutine lsda_pz81_xc_nm_wderivs

end module lsda_pz81
