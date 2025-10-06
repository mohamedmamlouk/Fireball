! fermie_spin.f90
! Collinear spin version of Fermi level / occupations determination.
! Keeps legacy scalar routine (fermie) untouched. This routine works with
! explicit spin channels (up/down) and sums them to match target total electrons.
!
! Contract:
!  Input:
!    norbitals              number of bands/orbitals per k
!    ztot                   target total electron count (sum over both spins)
!    eigen_up_k(norb,nk)    spin-up eigenvalues (eV)
!    eigen_dn_k(norb,nk)    spin-down eigenvalues (eV)
!  Output:
!    efermi                 Fermi level (eV) common to both spins (collinear)
!    foccupy_up, foccupy_dn occupations in [0,1]
!    ioccupy_up, ioccupy_dn integer flags (0/1) for each band,k
!
!  Notes:
!    - For non-magnetic initial runs you can pass the same matrix for up and dn.
!    - No global spin degeneracy factor is used; the charge is a direct sum of both channels.
!    - Temperature taken from modules (tempfe/kconvert) consistent with legacy code.
!
!  Future extension:
!    - When Hamiltonians differ per spin, just supply distinct eigen_up_k / eigen_dn_k.
!
subroutine fermie_collinear(norbitals, ztot, eigen_up_k, eigen_dn_k, efermi, &
     & ioccupy_up, ioccupy_dn, foccupy_up, foccupy_dn)
  use dimensions
  use constants_fireball
  use kpoints
  use scf
  implicit none
  integer, intent(in) :: norbitals
  real,    intent(in) :: ztot
  real,    intent(inout) :: eigen_up_k(norbitals, nkpoints)
  real,    intent(inout) :: eigen_dn_k(norbitals, nkpoints)
  real,    intent(out) :: efermi
  integer, intent(out) :: ioccupy_up(norbitals, nkpoints)
  integer, intent(out) :: ioccupy_dn(norbitals, nkpoints)
  real,    intent(out) :: foccupy_up(norbitals, nkpoints)
  real,    intent(out) :: foccupy_dn(norbitals, nkpoints)

  integer, parameter :: imax = 1000
  integer, parameter :: nmax = 5000
  real,    parameter :: tol  = 1.0d-10

  integer :: ikpoint, imu, inu, jkpoint, iter
  real :: emin, emax, qcharge, qztot, temp
  real :: delta_u, delta_d

  qztot = ztot
  ioccupy_up = 0; ioccupy_dn = 0
  foccupy_up = 0.0d0; foccupy_dn = 0.0d0

   ! Guard for T=0 K to avoid division by zero / NaN in Fermi smearing
   temp = max(tempfe/kconvert, 1.0d-12)

  ! Determine combined energy bounds (min over both, max over both)
  if (norbitals**2 * nkpoints**2 .lt. nmax) then
     emin = eigen_up_k(1,1); emax = eigen_up_k(norbitals,1)
     if (eigen_dn_k(1,1) < emin) emin = eigen_dn_k(1,1)
     if (eigen_dn_k(norbitals,1) > emax) emax = eigen_dn_k(norbitals,1)
     do ikpoint = 1, nkpoints
        do imu = 1, norbitals
           if (eigen_up_k(imu,ikpoint) < emin) emin = eigen_up_k(imu,ikpoint)
           if (eigen_up_k(imu,ikpoint) > emax) emax = eigen_up_k(imu,ikpoint)
           if (eigen_dn_k(imu,ikpoint) < emin) emin = eigen_dn_k(imu,ikpoint)
           if (eigen_dn_k(imu,ikpoint) > emax) emax = eigen_dn_k(imu,ikpoint)
           ! Simple degeneracy alignment separately per spin (reuse legacy logic)
           do jkpoint = ikpoint, nkpoints
              do inu = imu, norbitals
                 if (abs(eigen_up_k(imu,ikpoint)-eigen_up_k(inu,jkpoint)) < tol) then
                    eigen_up_k(inu,jkpoint) = 0.5d0*(eigen_up_k(imu,ikpoint)+eigen_up_k(inu,jkpoint))
                    eigen_up_k(imu,ikpoint) = eigen_up_k(inu,jkpoint)
                 end if
                 if (abs(eigen_dn_k(imu,ikpoint)-eigen_dn_k(inu,jkpoint)) < tol) then
                    eigen_dn_k(inu,jkpoint) = 0.5d0*(eigen_dn_k(imu,ikpoint)+eigen_dn_k(inu,jkpoint))
                    eigen_dn_k(imu,ikpoint) = eigen_dn_k(inu,jkpoint)
                 end if
              end do
           end do
        end do
     end do
  else
     emin = eigen_up_k(1,1); emax = eigen_up_k(norbitals,1)
     if (eigen_dn_k(1,1) < emin) emin = eigen_dn_k(1,1)
     if (eigen_dn_k(norbitals,1) > emax) emax = eigen_dn_k(norbitals,1)
     do ikpoint = 1, nkpoints
        do imu = 1, norbitals
           if (eigen_up_k(imu,ikpoint) < emin) emin = eigen_up_k(imu,ikpoint)
           if (eigen_up_k(imu,ikpoint) > emax) emax = eigen_up_k(imu,ikpoint)
           if (eigen_dn_k(imu,ikpoint) < emin) emin = eigen_dn_k(imu,ikpoint)
           if (eigen_dn_k(imu,ikpoint) > emax) emax = eigen_dn_k(imu,ikpoint)
        end do
     end do
  end if

  emax = emax + 0.20d0
  iter = 0
  qcharge = 0.0d0
  do while (abs(qcharge - qztot) > tol .and. iter <= imax)
     iter = iter + 1
     efermi = 0.5d0 * (emax + emin)
     qcharge = 0.0d0
     do ikpoint = 1, nkpoints
        do imu = 1, norbitals
           delta_u = (eigen_up_k(imu,ikpoint) - efermi)/temp
           delta_d = (eigen_dn_k(imu,ikpoint) - efermi)/temp

           ! Up channel
           if (delta_u > 10.0d0) then
              foccupy_up(imu,ikpoint) = 0.0d0; ioccupy_up(imu,ikpoint)=0
           else if (delta_u < -10.0d0) then
              foccupy_up(imu,ikpoint) = 1.0d0; ioccupy_up(imu,ikpoint)=1
           else
              foccupy_up(imu,ikpoint) = 1.0d0/(1.0d0+exp(delta_u))
              if (foccupy_up(imu,ikpoint) > 1.0d-5) then
                 ioccupy_up(imu,ikpoint)=1
              else
                 ioccupy_up(imu,ikpoint)=0
              end if
           end if

           ! Down channel
           if (delta_d > 10.0d0) then
              foccupy_dn(imu,ikpoint) = 0.0d0; ioccupy_dn(imu,ikpoint)=0
           else if (delta_d < -10.0d0) then
              foccupy_dn(imu,ikpoint) = 1.0d0; ioccupy_dn(imu,ikpoint)=1
           else
              foccupy_dn(imu,ikpoint) = 1.0d0/(1.0d0+exp(delta_d))
              if (foccupy_dn(imu,ikpoint) > 1.0d-5) then
                 ioccupy_dn(imu,ikpoint)=1
              else
                 ioccupy_dn(imu,ikpoint)=0
              end if
           end if

           qcharge = qcharge + (foccupy_up(imu,ikpoint) + foccupy_dn(imu,ikpoint))*weight_k(ikpoint)
        end do
     end do

     if (qcharge > qztot) then
        emax = efermi
     else
        emin = efermi
     end if
  end do

  if (iter > imax) then
     write (*,*) 'WARNING: fermie_collinear did not converge within iterations'
     write (*,*) ' qcharge=', qcharge, ' target=', qztot
  end if

end subroutine fermie_collinear

! Optional small dispatcher bridging legacy and spin modes.
subroutine fermie_dispatch(norbitals, ztot, eigen_up_k, eigen_dn_k, efermi, &
     & ioccupy_up, ioccupy_dn, foccupy_up, foccupy_dn, ispin)
  use kpoints
  implicit none
  integer, intent(in) :: norbitals, ispin
  real,    intent(in) :: ztot
  real,    intent(inout) :: eigen_up_k(norbitals, nkpoints)
  real,    intent(inout) :: eigen_dn_k(norbitals, nkpoints)
  real,    intent(out) :: efermi
  integer, intent(out) :: ioccupy_up(norbitals, nkpoints)
  integer, intent(out) :: ioccupy_dn(norbitals, nkpoints)
  real,    intent(out) :: foccupy_up(norbitals, nkpoints)
  real,    intent(out) :: foccupy_dn(norbitals, nkpoints)

  ! In non-spin mode (ispin=0) call legacy fermie and mirror results.
  if (ispin == 0) then
     call fermie(norbitals, ztot, eigen_up_k, efermi, ioccupy_up, foccupy_up)
     ! Mirror up -> down to keep arrays consistent
     ioccupy_dn = ioccupy_up
     foccupy_dn = foccupy_up
  else
     call fermie_collinear(norbitals, ztot, eigen_up_k, eigen_dn_k, efermi, &
          & ioccupy_up, ioccupy_dn, foccupy_up, foccupy_dn)
  end if
end subroutine fermie_dispatch
