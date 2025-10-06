! copyright info:
!
!                             @Copyright 2005
!                           Fireball Committee
! Brigham Young University - James P. Lewis, Chair
! Arizona State University - Otto F. Sankey
! Lawrence Livermore National Laboratory - Kurt Glaesemann
! Universidad de Madrid - Jose Ortega
! Universidad de Madrid - Pavel Jelinek
! Brigham Young University - Hao Wang

! Other contributors, past and present:
! Auburn University - Jian Jun Dong
! Arizona State University - Gary B. Adams
! Arizona State University - Kevin Schmidt
! Arizona State University - John Tomfohr
! Motorola, Physical Sciences Research Labs - Alex Demkov
! Motorola, Physical Sciences Research Labs - Jun Wang
! Ohio University - Dave Drabold
! University of Regensburg - Juergen Fritsch

!
! fireball-qmd is a free (GPLv3) open project.

! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.


! diag_k.f90
! Program Description
! ===========================================================================
!       This is  a subroutine of k-loop
! ===========================================================================
! Code written by:
! P. Jelinek
! Department of Thin Films
! Institute of Physics AS CR
! Cukrovarnicka 10
! Prague 6, CZ-162
! FAX +420-2-33343184
! Office telephone  +420-2-20318528
! email: jelinekp@fzu.cz
!
! ===========================================================================
!
! Program Declaration
! ===========================================================================
        subroutine diag_k ( )

        use configuration
        use density
        use dimensions
        use interactions
        use neighbor_map
        use kpoints
        use options
        use outputs
        use mpi_main
        use transport
        use scf
        use hartree_fock
        use module_dos
        implicit none

! Argument Declaration and Description
! ===========================================================================
! Input


! Local Parameters and Data Declaration
! ===========================================================================

! Local Variable Declaration and Description
! ===========================================================================
        integer ikpoint
        integer imu
        integer ispin_loop  ! loop variable for spin channels (+1 up, -1 down)
        real, dimension (3) :: k_temp

! Procedure
! ===========================================================================

! Now we have the real space hamiltonian and overlap. Compute the k-space
! Hamiltonian and overlap and diagonalize. First put the k-points into the
! KPOINTS file.
                                if (iwrteigen .eq. 1) then
                                        open (unit = 19, file = 'eigen.dat', status = 'unknown')
                                        open (unit = 20, file = 'ek.dat', status = 'unknown')
                                        if (ispin .eq. 2) then
                                                 open (unit = 21, file = 'ek_up.dat', status = 'unknown')
                                                 open (unit = 22, file = 'ek_dn.dat', status = 'unknown')
                                        end if
                                endif

! The eigenvectors of the overlap are always computed.
! Allocate the arrays for wavefunction coefficients
!       if (itdse .eq. 1) then
! JOM
! jel-nac
!        if (itdse .eq. 1 .or. imdet .eq. 1) then
        if (itdse .eq. 1 .or. imdet .ne. 0 .or. icDFT .eq. 1) then
! nothing to do, we already allocated these arrays
! JOM-info : for mdet they are allocated in init_mdet.f90
          write (*,*) ' save eigenstuff '
        else
         if (iqout .ne. 2) allocate (blowre (norbitals, norbitals, nkpoints))
         if (iqout .ne. 2 .and. icluster .ne. 1)                           &
     &      allocate (blowim (norbitals, norbitals, nkpoints))
         allocate (bbnkre (norbitals, norbitals, nkpoints))
         if (icluster .ne. 1)                                              &
     &      allocate (bbnkim (norbitals, norbitals, nkpoints))
                        allocate (eigen_k (norbitals, nkpoints))
                        if (ispin .eq. 2) then
                                ! Allocate spin-resolved storage if not yet allocated (mirrors diag_k_KS)
                                if (.not. allocated(eigen_up_k)) allocate(eigen_up_k(norbitals, nkpoints))
                                if (.not. allocated(eigen_dn_k)) allocate(eigen_dn_k(norbitals, nkpoints))
                                if (.not. allocated(bbnkre_up)) allocate(bbnkre_up(norbitals, norbitals, nkpoints))
                                if (.not. allocated(bbnkim_up)) allocate(bbnkim_up(norbitals, norbitals, nkpoints))
                                if (.not. allocated(bbnkre_dn)) allocate(bbnkre_dn(norbitals, norbitals, nkpoints))
                                if (.not. allocated(bbnkim_dn)) allocate(bbnkim_dn(norbitals, norbitals, nkpoints))
                                if (.not. allocated(blowre_up)) allocate(blowre_up(norbitals, norbitals, nkpoints))
                                if (.not. allocated(blowim_up) .and. iqout .ne. 2 .and. icluster .ne. 1) allocate(blowim_up(norbitals, norbitals, nkpoints))
                                if (.not. allocated(blowre_dn)) allocate(blowre_dn(norbitals, norbitals, nkpoints))
                                if (.not. allocated(blowim_dn) .and. iqout .ne. 2 .and. icluster .ne. 1) allocate(blowim_dn(norbitals, norbitals, nkpoints))
                        end if
        endif

! reset Green func. for DOS
                                if (iwrtdos .eq. 1) then
                                        green = (0.0d0, 0.0d0)
                                        if (ispin .eq. 2) then
                                                green_up = (0.0d0, 0.0d0)
                                                green_dn = (0.0d0, 0.0d0)
                                        end if
                                end if

!$omp parallel do private (k_temp)
        do ikpoint = 1, nkpoints

! The subroutine kspace wants the k-vector in inverse angstrom units.
! NOT pi/alat units.
         k_temp(:) = special_k(:,ikpoint)

                        if (ispin .ne. 2) then
                                if (wrtout) write(*,*) ' Call diagonalizer for Hamiltonian.'
                                ! Original scalar/spinless path
                                call kspace (nprocs, my_proc, Kscf, iqout, icluster,  &
          &                iwrteigen, ikpoint, k_temp,       &
          &                nkpoints, iwrtdos, iwrthop, iwrtatom, itrans, igap)
                        else
                                ! Collinear spin: perform two explicit diagonalizations (UP then DOWN)
                                do ispin_loop = +1, -1, -2
                                        if (wrtout) then
                                                if (ispin_loop .eq. +1) then
                                                        write(*,*) ' Call diagonalizer for Hamiltonian_up.'
                                                else
                                                        write(*,*) ' Call diagonalizer for Hamiltonian_dn.'
                                                end if
                                        end if
                                        if (iwrtdos .ge. 1) then
                                                if (ispin_loop .eq. +1) then
                                                        dos_spin_channel = +1
                                                else if (ispin_loop .eq. -1) then
                                                        dos_spin_channel = -1
                                                end if
                                        end if
                                        call kspace (nprocs, my_proc, Kscf, iqout, icluster,  &
          &                iwrteigen, ikpoint, k_temp,       &
          &                nkpoints, iwrtdos, iwrthop, iwrtatom, itrans, igap)
                                        ! Store per-spin eigenvalues and wavefunction info
                                        if (ispin_loop .eq. +1) then
                                                eigen_up_k(:,ikpoint) = eigen_k(:,ikpoint)
                                                bbnkre_up(:,:,ikpoint) = bbnkre(:,:,ikpoint)
                                                if (icluster .ne. 1) bbnkim_up(:,:,ikpoint) = bbnkim(:,:,ikpoint)
                                                if (iqout .ne. 2) then
                                                        blowre_up(:,:,ikpoint) = blowre(:,:,ikpoint)
                                                        if (icluster .ne. 1 .and. allocated(blowim)) blowim_up(:,:,ikpoint) = blowim(:,:,ikpoint)
                                                end if
                                        else if (ispin_loop .eq. -1) then
                                                eigen_dn_k(:,ikpoint) = eigen_k(:,ikpoint)
                                                bbnkre_dn(:,:,ikpoint) = bbnkre(:,:,ikpoint)
                                                if (icluster .ne. 1) bbnkim_dn(:,:,ikpoint) = bbnkim(:,:,ikpoint)
                                                if (iqout .ne. 2) then
                                                        blowre_dn(:,:,ikpoint) = blowre(:,:,ikpoint)
                                                        if (icluster .ne. 1 .and. allocated(blowim)) blowim_dn(:,:,ikpoint) = blowim(:,:,ikpoint)
                                                end if
                                        end if
                                        ! Spin-resolved DOS accumulation inside this loop if requested
                                        if (iwrtdos .ge. 1) call dos (weight_k(ikpoint), k_temp)
                                end do
                                if (iwrtdos .ge. 1) dos_spin_channel = 0
                                cycle  ! Skip legacy single-pass + DOS code below
                        end if

! CGP
! If DOS requested, ensure hamk is built for the specific k before DOS and
! accumulate into correct spin buffers in collinear mode without KS driver.
                                 if (iwrtdos .ge. 1) then
                                         ! Non-spin DOS accumulation (spin case handled in spin loop earlier)
                                         call dos (weight_k(ikpoint), k_temp)
                                 endif
         if (iwrtatom .ge. 1) then
          call hamilt_atom (weight_k(ikpoint), k_temp)
         endif
! end CGP

         if (itrans .eq. 1) then
          call assemble_t12_bare (k_temp, ikpoint, weight_k(ikpoint))
         endif

! Write out the eigenvalues for the band structure.  The first time write out
! nkpoints, and norbitals.
         if (ikpoint .eq. 1) then
!         if (iPRESSURE .eq. 1) write (18,*) nkpoints
          if (iwrteigen .eq. 1) write (19,*) nkpoints, norbitals_new
         end if
!        if (iPRESSURE .eq. 1)                                            &
!    &       write (18,100) special_k(:,ikpoint), weight_k(ikpoint)

                        if (iwrteigen .eq. 1) then
                          write (19,*) ' ------ the energy eigenvalues ----'
                          write (19,100) (eigen_k(imu,ikpoint), imu = 1, norbitals_new)
                          write (20,101, advance="no") ikpoint
                          do imu = 1, norbitals_new
                                write (20,102, advance="no") eigen_k(imu,ikpoint)
                          enddo
                          write (20,*)
                          if (ispin .eq. 2) then
                                  ! Write per-spin eigenvalues collected earlier
                                  write (21,101, advance="no") ikpoint
                                  do imu = 1, norbitals_new
                                          write (21,102, advance="no") eigen_up_k(imu,ikpoint)
                                  end do
                                  write (21,*)
                                  write (22,101, advance="no") ikpoint
                                  do imu = 1, norbitals_new
                                          write (22,102, advance="no") eigen_dn_k(imu,ikpoint)
                                  end do
                                  write (22,*)
                          end if


!          write (20,101) ikpoint,(eigen_k(imu,ikpoint), imu=1,norbitals_new)
         end if

        end do ! do ikpoint

! Close output file
!        close (unit = 18)
                  if (iwrteigen .eq. 1) then
                          close (unit = 19)
                          close (unit = 20)
                          if (ispin .eq. 2) then
                                  close (unit = 21)
                                  close (unit = 22)
                          end if
                  endif


! Format Statements
! ===========================================================================
100     format (2x, 4(2x,f11.5))
101     format (i4)
102     format (f11.5)



        return
      end subroutine diag_k
