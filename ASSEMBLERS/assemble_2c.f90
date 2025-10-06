! copyright info:
!
!                             @Copyright 2006
!                           Fireball Committee
! Brigham Young University - James P. Lewis, Chair
! Arizona State University - Otto F. Sankey
! Universidad de Madrid - Jose Ortega
! Academy of Sciences of the Czech Republic - Pavel Jelinek

! Other contributors, past and present:
! Auburn University - Jian Jun Dong
! Arizona State University - Gary B. Adams
! Arizona State University - Kevin Schmidt
! Arizona State University - John Tomfohr
! Lawrence Livermore National Laboratory - Kurt Glaesemann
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

 
! assemble_2c.f90
! Program Description
! ===========================================================================
!       This routine assembles all of the two-center and degenerate
! two-center interactions.
!
! ===========================================================================
! Code written by:
! James P. Lewis
! Department of Physics and Astronomy
! Brigham Young University
! N233 ESC P.O. Box 24658 
! Provo, UT 841184602-4658
! FAX 801-422-2265
! Office telephone 801-422-7444
!
! Program Declaration
! ===========================================================================
        subroutine assemble_2c (nprocs, iforce, iordern, ioff2c)
        use configuration
        use constants_fireball
        use dimensions
        use forces
        use interactions
        use neighbor_map
        use options, only: idipole, itheory_xc, iks, iqout, verbosity
        implicit none
 
! Argument Declaration and Description
! ===========================================================================
! Input
        integer, intent (in) :: iforce
        integer, intent (in) :: iordern
        integer, intent (in) :: nprocs
 
! 15 different two-center interactions
        integer, intent (in), dimension (1:24) :: ioff2c

! Local Parameters and Data Declaration
! ===========================================================================
 
! Local Variable Declaration and Description
! ===========================================================================
        integer iatom
        integer iatomstart
        integer ierror
        integer imu
        integer in1
        integer in2
        integer in3
        integer ineigh
        integer interaction
        integer inu
        integer isorp
        integer jatom
        integer kforce
        integer matom
        integer mbeta
        integer mneigh_self
        integer my_proc
        integer natomsp
        integer ix
        integer iy
        integer iz
        integer kfind
 
        real y
 
        real, dimension (numorb_max, numorb_max) :: bcna
        real, dimension (3, numorb_max, numorb_max) :: bcnapx
        real, dimension (numorb_max, numorb_max) :: bcnax
        real, dimension (3, 3, 3) :: deps
        real, dimension (3, 3) :: eps
        real, dimension (3) :: r1
        real, dimension (3) :: r2
        real, dimension (3) :: r21
        real, dimension (3) :: sighat
        real, dimension (numorb_max, numorb_max) :: sx
        real, dimension (3, numorb_max, numorb_max) :: spx
        real, dimension (numorb_max, numorb_max) :: tx
        real, dimension (3, numorb_max, numorb_max) :: tpx
        real, dimension (numorb_max, numorb_max) :: dipx
        real, dimension (3, numorb_max, numorb_max) :: dippx

! BTN communication domain
        integer MPI_BTN_WORLD, MPI_OPT_WORLD, MPI_BTN_WORLD_SAVE
        common  /btnmpi/ MPI_BTN_WORLD, MPI_OPT_WORLD, MPI_BTN_WORLD_SAVE

! Allocate Arrays
! ===========================================================================

! Procedure
! ===========================================================================
! Initialize interactions (only if allocated to avoid segfaults)
        if (allocated(vna))     vna   = 0.0d0

! necessary because these arrays will be partially computed and then summed
! over the procs
        if (allocated(s_mat))   s_mat = 0.0d0
        if (allocated(t_mat))   t_mat = 0.0d0
        if (allocated(sp_mat))  sp_mat = 0.0d0
        if (allocated(tp_mat))  tp_mat = 0.0d0
        if (allocated(dipcm))   dipcm = 0.0d0
        if (allocated(dipc))    dipc = 0.0d0
        if (allocated(dippcm))  dippcm = 0.0d0
        if (allocated(dippc))   dippc = 0.0d0

! Determine which atoms are assigned to this processor.
        if (iordern .eq. 1) then
         call MPI_COMM_RANK (MPI_BTN_WORLD, my_proc, ierror)
         natomsp = natoms/nprocs
         if (my_proc .lt. mod(natoms,nprocs)) then
          natomsp = natomsp + 1
          iatomstart = natomsp*my_proc + 1
         else
          iatomstart = (natomsp + 1)*mod(natoms,nprocs)                 &
                      + natomsp*(my_proc - mod(natoms,nprocs)) + 1
         end if
        else
         iatomstart = 1
         natomsp = natoms
        end if

! Loop over the atoms in the central cell.
!!$omp parallel do private (ineigh, in1, in2, in3, jatom, matom, mbeta, kforce) &
!!$omp  private (r1, r2, r21, y, sighat, eps, deps, interaction, isorp) &
!!$omp  private (sx, spx, tx, tpx, bcna, bcnapx, bcnax, imu, inu)
 
                                do iatom = iatomstart, iatomstart - 1 + natomsp

! Defensive check: neighbors count must fit into allocated arrays
                                 if (neighn(iatom) .gt. size(s_mat,3)) then
                                         write (*,*) 'assemble_2c ERROR: neighn(iatom) exceeds neigh_max:' , &
                 &                 ' iatom=', iatom, ' neighn=', neighn(iatom),          &
                 &                 ' neigh_max=', size(s_mat,3)
                                         stop 1
                                 end if

                                 matom = neigh_self(iatom)
! Defensive check: ensure neigh_self is a valid neighbor index
                                 if (matom .lt. 1 .or. matom .gt. neighn(iatom)) then
                                         if (verbosity .ge. 1) then
                                                 write (*,*) 'assemble_2c WARN: neigh_self invalid. Attempting fix:', &
                 &                   ' iatom=', iatom, ' neigh_self=', matom, ' neighn=', neighn(iatom)
                                         end if
                                         kfind = -1
                                         do kfind = 1, neighn(iatom)
                                                 if (neigh_b(kfind,iatom) .eq. 0 .and. neigh_j(kfind,iatom) .eq. iatom) then
                                                         exit
                                                 end if
                                         end do
                                         if (kfind .ge. 1 .and. kfind .le. neighn(iatom)) then
                                                 matom = kfind
                                         else
                                                 write (*,*) 'assemble_2c ERROR: could not determine self-neighbor for iatom=', iatom
                                                 stop 2
                                         end if
                                 end if
         r1(:) = ratom(:,iatom)
         in1 = imass(iatom)
 
! Loop over the neighbors of each iatom.
                                 do ineigh = 1, neighn(iatom)          ! <==== loop over i's neighbors
! Defensive check: ensure ineigh is within allocated bounds
                                        if (ineigh .lt. 1 .or. ineigh .gt. size(s_mat,3)) then
                                                write (*,*) 'assemble_2c ERROR: ineigh out of bounds for iatom=', iatom, &
                 &                 ' ineigh=', ineigh, ' neigh_max=', size(s_mat,3)
                                                stop 3
                                        end if
          mbeta = neigh_b(ineigh,iatom)
          jatom = neigh_j(ineigh,iatom)
          r2(:) = ratom(:,jatom) + xl(:,mbeta)
          in2 = imass(jatom)
 
! SET-UP STUFF
! ****************************************************************************
! Find r21 = vector pointing from r1 to r2, the two ends of the bondcharge.
! This gives us the distance dbc (or y value in the 2D grid).
          r21(:) = r2(:) - r1(:)
          y = sqrt(r21(1)*r21(1) + r21(2)*r21(2) + r21(3)*r21(3))
 
! Find the unit vector in sigma direction.
          if (y .lt. 1.0d-05) then
           sighat(1) = 0.0d0
           sighat(2) = 0.0d0
           sighat(3) = 1.0d0
          else
           sighat(:) = r21(:)/y
          end if
 
          call epsilon (r2, sighat, eps)
          call deps2cent (r1, r2, eps, deps)
 
! ****************************************************************************
!
! CALL DOSCENTROS AND GET S AND T
! ****************************************************************************
! The derivatives are tpx and spx, where p means derivative and x means crytal
! coordinates. The derivatives are:  d/d(b1) <phi(r-b1) ! O ! phi(r-b2)>
! where O = 1 (for overlap), or T.  The derivative is a vector in crystal
! coordinates and is stored in tp(ix,imu,inu,iatom,ineigh). The subroutine
! returns the derivative for just that one value of iatom and ineigh, and the
! result is returned in the arguement list, tpx(3,4,4) or spx(3,4,4).  The
! derivatives are computed only if iforce = 1 !
! For these interactions, there are no subtypes and isorp = 0
          isorp = 0
          interaction = 1
          in3 = in2
          call doscentros (interaction, isorp, iforce, in1, in2, in3, y,&
     &                     eps, deps, sx, spx)
 
          isorp = 0
          interaction = 13
          in3 = in2
          call doscentros (interaction, isorp, iforce, in1, in2, in3, y,&
     &                     eps, deps, tx, tpx)
 
! Write s and t to appropriate arrays
! Bounds guard: ensure num_orb does not exceed allocated matrix dimensions
                                        if (num_orb(in1) .gt. size(s_mat,1) .or. num_orb(in2) .gt. size(s_mat,2)) then
                                                write (*,*) 'assemble_2c ERROR: num_orb exceeds numorb_max for pair (in1,in2)=', in1, in2, &
                 &                 ' num_orb(in1)=', num_orb(in1), ' num_orb(in2)=', num_orb(in2), &
                 &                 ' numorb_max=', size(s_mat,1)
                                                stop 4
                                        end if
                                        do inu = 1, num_orb(in2)
                                         do imu = 1, num_orb(in1)
            s_mat(imu,inu,ineigh,iatom) = sx(imu,inu)
            t_mat(imu,inu,ineigh,iatom) = tx(imu,inu)

            if (iforce .eq. 1) then
             sp_mat(:,imu,inu,ineigh,iatom) = spx(:,imu,inu)
             tp_mat(:,imu,inu,ineigh,iatom) = tpx(:,imu,inu)
            end if
           end do
          end do

! Sometimes while running diagnostics, we may want to turn off the overlap.
! We certainly do not want all of the overlap interactions to be zero, but
! instead we would want the unity matrix.
          if (ioff2c(1) .eq. 0) then
           if (ineigh .eq. matom) then
            do inu = 1, num_orb(in2)
             do imu = 1, num_orb(in2)
              s_mat(imu,inu,ineigh,iatom) = 0.0d0
             end do
              s_mat(inu,inu,ineigh,iatom) = 1.0d0
            end do
           end if
          end if

! ****************************************************************************
!
! CALL DOSCENTROS AND GET VNA FOR ATOM CASE
! ****************************************************************************
! The vna 2 centers are: ontop (L), ontop (R), and atm.
! First, do vna_atom case. Here we compute <i | v(j) | i> matrix elements.
 
! If r1 = r2, then this is a case where the two wavefunctions are at the
! same site, but the potential vna is at a different site (atm case).
          isorp = 0
          kforce = 1                             ! don't calculate forces here
          interaction = 4
          in3 = in1
          call doscentros (interaction, isorp, kforce, in1, in2, in3, y,&
     &                     eps, deps, bcnax, bcnapx)
 
                                        if (num_orb(in1) .gt. size(vna,1) .or. num_orb(in3) .gt. size(vna,2)) then
                                                write (*,*) 'assemble_2c ERROR: num_orb exceeds vna dims (atom case) (in1,in3)=', in1, in3
                                                stop 5
                                        end if
                                        do inu = 1, num_orb(in3)
                                         do imu = 1, num_orb(in1)
!$omp atomic
            vna(imu,inu,matom,iatom) =                                  &
     &      vna(imu,inu,matom,iatom) + bcnax(imu,inu)*eq2
           end do
          end do


! ****************************************************************************
!
! CALL DOSCENTROS AND GET VNA FOR ONTOP CASE
! ****************************************************************************
! if r1 .ne. r2, then this is a case where the potential is located
! at one of the sites of a wavefunction (ontop case).
          if (iatom .eq. jatom .and. mbeta .eq. 0) then
 
! Do nothing here - special case. Interaction already calculated in atm case.
 
          else
 
! For the vna_ontopl case, the potential is in the first atom (iatom):
! Neutral atom piece
           isorp = 0
           interaction = 2
           in3 = in2
           call doscentros (interaction, isorp, kforce, in1, in1, in3,  &
     &                      y, eps, deps, bcnax, bcnapx)
 
                                         if (num_orb(in1) .gt. size(vna,1) .or. num_orb(in3) .gt. size(vna,2)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds vna dims (ontopL copy) (in1,in3)=', in1, in3
                                                 stop 6
                                         end if
                                         do inu = 1, num_orb(in3)
                                                do imu = 1, num_orb(in1)
             bcna(imu,inu) = bcnax(imu,inu)
            end do
           end do

! For the vna_ontopr case, the potential is in the second atom (jatom):
! Neutral atom piece
           isorp = 0
           interaction = 3
           in3 = in2
           call doscentros (interaction, isorp, kforce, in1, in2, in3,  &
     &                      y, eps, deps, bcnax, bcnapx)
 
                                         if (num_orb(in1) .gt. size(bcna,1) .or. num_orb(in3) .gt. size(bcna,2)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds bcna dims (ontopR add) (in1,in3)=', in1, in3
                                                 stop 7
                                         end if
                                         do inu = 1, num_orb(in3)
                                                do imu = 1, num_orb(in1)
!$omp atomic
             bcna(imu,inu) = bcna(imu,inu) + bcnax(imu,inu)
            end do
           end do


! Now put into vna.
                                         if (num_orb(in1) .gt. size(vna,1) .or. num_orb(in3) .gt. size(vna,2)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds vna dims (ontop to vna) (in1,in3)=', in1, in3
                                                 stop 8
                                         end if
                                         do inu = 1, num_orb(in3)
                                                do imu = 1, num_orb(in1)
!$omp atomic
             vna(imu,inu,ineigh,iatom) =                                &
     &       vna(imu,inu,ineigh,iatom) + bcna(imu,inu)*eq2
            end do
           end do

! End if for r1 .ne. r2 case
          end if

! JIMM: we read here the Z,Y,X dipole matrix elements and derivatives
!       for the dipole long-range theory

! ****************************************************************************
! CALL DOSCENTROS AND GET DIP Z
! ****************************************************************************
           isorp = 0
           interaction = 9
           in3 = in2
           call doscentros (interaction, isorp, iforce, in1, in2, in3, y,     &
      &                     eps, deps, dipx, dippx)

                                         if (num_orb(in1) .gt. size(dip,1) .or. num_orb(in2) .gt. size(dip,2)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds dip dims (Z) (in1,in2)=', in1, in2
                                                 stop 9
                                         end if
                                         do inu = 1, num_orb(in2)
                                                do imu = 1, num_orb(in1)
             dip(imu,inu,ineigh,iatom) = dipx(imu,inu)
             dipcm(3,imu,inu) = dipx(imu,inu)
             if (iforce .eq. 1) then 
                dippcm(:,3,imu,inu) = dippx(:,imu,inu)
                !if (itheory_xc .eq. 4) dipp(:,imu,inu,ineigh,iatom) = dippx(:,imu,inu)
                dipp(:,imu,inu,ineigh,iatom) = dippx(:,imu,inu)
             end if ! end if iforce = 1
            end do
           end do


! ****************************************************************************
! CALL DOSCENTROS AND GET DIP Y
! ****************************************************************************
          if (idipole .eq. 1 .or. iqout .eq. 7) then
           isorp = 0
           interaction = 10
           in3 = in2
           call doscentrosDipY (interaction, isorp, iforce, in1, in2, in3, y,   &
      &                     eps, deps, dipx, dippx)

                                         if (num_orb(in1) .gt. size(dipcm,2) .or. num_orb(in2) .gt. size(dipcm,3)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds dipcm dims (Y) (in1,in2)=', in1, in2
                                                 stop 10
                                         end if
                                         do inu = 1, num_orb(in2)
                                                do imu = 1, num_orb(in1)
             dipcm(2,imu,inu) = dipx(imu,inu)
             if (iforce .eq. 1) dippcm(:,2,imu,inu) = dippx(:,imu,inu)
            end do
           end do

! ****************************************************************************
! CALL DOSCENTROS AND GET DIP X
! ****************************************************************************
           isorp = 0
           interaction = 11
           in3 = in2
           call doscentrosDipX (interaction, isorp, iforce, in1, in2, in3, y,   &
      &                     eps, deps, dipx, dippx)

                                         if (num_orb(in1) .gt. size(dipcm,2) .or. num_orb(in2) .gt. size(dipcm,3)) then
                                                 write (*,*) 'assemble_2c ERROR: num_orb exceeds dipcm dims (X) (in1,in2)=', in1, in2
                                                 stop 11
                                         end if
                                         do inu = 1, num_orb(in2)
                                                do imu = 1, num_orb(in1)
             dipcm(1,imu,inu) = dipx(imu,inu)
             if (iforce .eq. 1) dippcm(:,1,imu,inu)  = dippx(:,imu,inu)
            end do
           end do

! ****************************************************************************
! Rotate dipole vector to finally obtain dipole-vector in crystal coordinates 
!(2-nd rotation; the orbitals are already rotated in "doscentros")
! ****************************************************************************
           do ix = 1, 3
            do iy = 1, 3
             dipc(ix,:,:,ineigh,iatom) = dipc(ix,:,:,ineigh,iatom) + eps(ix,iy) *dipcm(iy,:,:)
            enddo
           enddo

!  DERIVATIVES: Compute dippc from dippcm, eps and deps. First index (ix): x,y,z:
!  derivation coordinate. Second index: component of the dipole (X,Y,Z). third
!  e.g. dippc(2,3,:,:,:,:) means the derivative with respect to y of the z-component of
!  the dipole vector;
!  fourth indexes: mu,nu orbitals.  
!  The final value is dippc.
!  dippcm from "doscentros" is an intermediate value in which the orbitals are rotated 
!  but not the dipole-vector 
!
           do ix = 1,3
            do iy = 1,3
             do iz = 1,3
              dippc(ix,iy,:,:,ineigh,iatom) = dippc(ix,iy,:,:,ineigh,iatom)+deps(ix,iy,iz)*dipcm(iz,:,:) &
                &                             + eps(iy,iz)*dippcm(ix,iz,:,:)
             enddo
            enddo
           enddo

          end if ! idipole = 1

       if (iks .eq. 1 .and. idipole .eq. 0) then

          isorp = 0
          interaction = 9
          in3 = in2
          call doscentros (interaction, isorp, iforce, in1, in2, in3, y, &
     &                     eps, deps, dipx, dippx)

                                        if (num_orb(in1) .gt. size(dip,1) .or. num_orb(in2) .gt. size(dip,2)) then
                                                write (*,*) 'assemble_2c ERROR: num_orb exceeds dip dims (iks dip) (in1,in2)=', in1, in2
                                                stop 12
                                        end if
                                        do inu = 1, num_orb(in2)
                                         do imu = 1, num_orb(in1)
            dip(imu,inu,ineigh,iatom) = dipx(imu,inu)
            !if (iforce .eq. 1) dipp(:,imu,inu,ineigh,iatom) = dippx(:,imu,inu)
           end do
          end do

        end if !end if iks .eq. 1 .and. idipole .eq. 0

! ****************************************************************************
! End loop over iatom and its neighbors - jatom.
         end do
        end do


! Format Statements
! ===========================================================================
100     format(9f8.4)  
234     format(3f8.4)

        return
        end subroutine assemble_2c
