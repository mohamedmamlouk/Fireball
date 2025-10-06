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
! C.Gonzalez Pascual, UAM, Spain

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


! writeout_dos.f90
! Program Description
! ===========================================================================
! This routine writes the calculates and writes the DOS of the atoms we want
! (from natom_beg to natom_end). If iwrttip writes the DOS (in a special format
! in the tip_e_str.inp we need in the STM calculation
! ===========================================================================
! Code written by:
! Cesar Gonzalez Pascual
! Departamento de Fisica Teorica de la Materia Condensada
! Facultad de Ciencias. Universidad Autonoma de Madrid
! E28049 Madird SPAIN
! FAX +34-91 3974950
! Office Telephone +34-91 3978648
! modified by P. Jelinek
! ==========================================================================

  subroutine writeout_dos( )

        use dimensions
        use interactions
        use neighbor_map
        use module_dos
        use configuration
  use charges
  use options

        implicit none

! Argument Declaration and Description
! Input

! Output

! Local Parameters and Data Declaration
! ===========================================================================
       real, parameter :: pi=3.141592653589793230d0

! Local Variable Declaration and Description
! ==========================================================================
        character(80)   :: titf1
        character(80)   :: titf2
        character(3)    :: tit1
        integer         :: iatom
        integer         :: jatom
        integer         :: iorb
        integer         :: jorb
        integer         :: norbi
        integer         :: norbj
        integer         :: ie
  integer         :: f1
  integer         :: f2
  integer         :: f1_up
  integer         :: f1_dn
  integer         :: f2_up
  integer         :: f2_dn
        integer         :: in1
        integer         :: in2
  integer         :: fall
  integer         :: fall_up
  integer         :: fall_dn
        integer         :: nsteps_tip
        real            :: energy
        real            :: ener_tip_bottom
  real            :: dos_tot
        real            :: dos_min
  real            :: dos_atoms
  real            :: dos_atoms_up
  real            :: dos_atoms_dn
  real            :: charge_atoms
  real            :: charge_atoms_up
  real            :: charge_atoms_dn
  real            :: scale
        real, dimension(numorb_max)  :: dos_orb
  real, dimension(numorb_max)  :: dos_orb_up
  real, dimension(numorb_max)  :: dos_orb_dn
        real, dimension(natom_beg:natom_end,numorb_max)  :: dos_orb_aux
  real, dimension(natom_beg:natom_end,numorb_max)  :: dos_orb_aux_up
  real, dimension(natom_beg:natom_end,numorb_max)  :: dos_orb_aux_dn
        real, dimension(natom_beg:natom_end)  :: charge_atom
  real, dimension(natom_beg:natom_end)  :: charge_atom_up
  real, dimension(natom_beg:natom_end)  :: charge_atom_dn
        real, dimension(natom_beg:natom_end,numorb_max)  :: charge_orb
  real, dimension(natom_beg:natom_end,numorb_max)  :: charge_orb_up
  real, dimension(natom_beg:natom_end,numorb_max)  :: charge_orb_dn
  ! Local logical flags for file existence checks
  logical :: ex_ch, ex_ch_up, ex_ch_dn

! Procedure
! ===========================================================================
! Enforce presence of required charge files for spin DOS when ifixcharge=1.
! We require three files: CHARGES, CHARGES_UP, CHARGES_DN to avoid ambiguous
! initialization that could distort the projected DOS partition by spin.
  if (ispin .eq. 2 .and. ifixcharge .eq. 1) then
        inquire(file='CHARGES',    exist=ex_ch)
        inquire(file='CHARGES_UP', exist=ex_ch_up)
        inquire(file='CHARGES_DN', exist=ex_ch_dn)
        if (.not. (ex_ch .and. ex_ch_up .and. ex_ch_dn)) then
          write(*,*) 'ERROR(writeout_dos): Required files CHARGES, CHARGES_UP, CHARGES_DN missing with ifixcharge=1 and ispin=2.'
          write(*,*) '  Present flags: CHARGES=',ex_ch,' CHARGES_UP=',ex_ch_up,' CHARGES_DN=',ex_ch_dn
          stop 1
        end if
      end if

! Initialize some things and open DOS files per atom
      do iatom = natom_beg,natom_end
        write (tit1,'(i3.3)') iatom
        if (ispin .ne. 2) then
          titf1 = 'dens_'//tit1//'.dat'
          titf2 = 'char_'//tit1//'.dat'
          f1 = 10 + iatom
          open (unit=f1, file=titf1)
          f2 = 10 + iatom + natom_end
          open (unit=f2, file=titf2)
        end if
        if (ispin .eq. 2) then
          f1_up = 1000 + iatom
          f1_dn = 2000 + iatom
          f2_up = 3000 + iatom
          f2_dn = 4000 + iatom
          open (unit=f1_up, file='dens_UP_'//tit1//'.dat')
          open (unit=f1_dn, file='dens_DN_'//tit1//'.dat')
          open (unit=f2_up, file='char_UP_'//tit1//'.dat')
          open (unit=f2_dn, file='char_DN_'//tit1//'.dat')
        end if
      end do

      if (iwrttip .ge. 1) open(9,file='tip_e_str.inp',status='unknown')

      if (ispin .ne. 2) then
        fall = (10 + natom_end) + (10 + natom_end) ! placeholder; overwritten below using f2 + 1
        fall = f2 + 1
        open (unit=fall, file='dens_TOT.dat')
      else
        ! Spin mode: do NOT create a combined dens_TOT.dat. Provide only per-spin totals.
      ! If a leftover dens_TOT.dat exists from a previous non-spin or older spin run, delete it to avoid confusion.
      inquire(file='dens_TOT.dat', exist=ex_ch)
      if (ex_ch) then
        open(newunit=f1, file='dens_TOT.dat')
        close(f1, status='delete')
      end if
        fall_up = 8001
        fall_dn = 8002
        open (unit=fall_up, file='dens_TOT_UP.dat')
        open (unit=fall_dn, file='dens_TOT_DN.dat')
      end if

  ! Write DOS consistently per spin channel for all modes.
  ! No doubling in nospin; totals in spin mode are obtained by UP+DN.
  scale = 1.0d0

      dos_orb     = 0.0d0
      dos_orb_up  = 0.0d0
      dos_orb_dn  = 0.0d0
      dos_orb_aux    = 0.0d0
      dos_orb_aux_up = 0.0d0
      dos_orb_aux_dn = 0.0d0
      charge_orb     = 0.0d0
      charge_orb_up  = 0.0d0
      charge_orb_dn  = 0.0d0
      nsteps_tip = 0
      energy = ener_beg

! Loop over energy grid
      do ie = 1, nener
        if(iwrttip .ge. 1) then
          if (energy .gt. ener_min .and. energy .lt. ener_max) then
            nsteps_tip = nsteps_tip + 1
            if (nsteps_tip .eq. 1) ener_tip_bottom = energy - efermi
          end if
        end if

        norbi = 0
        dos_atoms      = 0.0d0
        charge_atoms   = 0.0d0
        dos_atoms_up   = 0.0d0
        dos_atoms_dn   = 0.0d0
        charge_atoms_up= 0.0d0
        charge_atoms_dn= 0.0d0

        do iatom = natom_beg, natom_end
          in1 = imass(iatom)
          if (ispin .ne. 2) then
            f1 = 10 + iatom
            f2 = 10 + iatom + natom_end
          end if
          ! IMPORTANT: For spin-resolved output we must reset the unit numbers
          ! for each atom inside the energy loop. Previously, f1_up/f1_dn/etc
          ! were only set during the initial file-open loop (outside the
          ! energy loop). As a result they retained the values corresponding
          ! to the LAST atom and every atom's data was written into the last
          ! atom's spin files, leaving earlier atoms (e.g. atom 001) empty
          ! and duplicating lines in the last atom file. Recompute here.
          if (ispin .eq. 2) then
            f1_up = 1000 + iatom
            f1_dn = 2000 + iatom
            f2_up = 3000 + iatom
            f2_dn = 4000 + iatom
          end if
          dos_orb = 0.0d0
          dos_orb_up = 0.0d0
          dos_orb_dn = 0.0d0
          do iorb = 1, num_orb(in1)
            norbi = norbi + 1
            if (ispin .eq. 2) then
              dos_orb_up(iorb) = -1.0d0/pi * imag(green_up(norbi,norbi,ie))
              dos_orb_dn(iorb) = -1.0d0/pi * imag(green_dn(norbi,norbi,ie))
              ! Do not form combined spin-summed DOS (user request); keep dos_orb unused in spin mode.
              dos_orb(iorb) = 0.0d0
            else
              dos_orb(iorb) = -1.0d0/pi * imag(green(norbi,norbi,ie))
            end if

            dos_min = min(dos_orb(iorb), dos_orb_aux(iatom,iorb))
            charge_orb(iatom,iorb) = charge_orb(iatom,iorb) + &
              ener_step*(dos_min + abs(dos_orb(iorb)-dos_orb_aux(iatom,iorb))/2.0d0)

            if (ispin .eq. 2) then
              dos_min = min(dos_orb_up(iorb), dos_orb_aux_up(iatom,iorb))
              charge_orb_up(iatom,iorb) = charge_orb_up(iatom,iorb) + &
                ener_step*(dos_min + abs(dos_orb_up(iorb)-dos_orb_aux_up(iatom,iorb))/2.0d0)
              dos_min = min(dos_orb_dn(iorb), dos_orb_aux_dn(iatom,iorb))
              charge_orb_dn(iatom,iorb) = charge_orb_dn(iatom,iorb) + &
                ener_step*(dos_min + abs(dos_orb_dn(iorb)-dos_orb_aux_dn(iatom,iorb))/2.0d0)
            end if

            if(iwrttip .ge. 1) then
              if(energy .gt. ener_min .and. energy .lt. ener_max) then
                norbj= 0
                do jatom = natom_beg,natom_end
                  in2 = imass(jatom)
                  do jorb = 1,num_orb(in2)
                    norbj = norbj + 1
                    write(9,*) imag(green(norbi,norbj,ie)), real(green(norbi,norbj,ie))
                    write(9,*) -imag(green(norbi,norbj,ie)), real(green(norbi,norbj,ie))
                    write(9,*) -1.0d0/pi*imag(green(norbi,norbj,ie))
                  end do
                end do
              end if
            end if

            dos_orb_aux(iatom,iorb) = dos_orb(iorb)
            if (ispin .eq. 2) then
              dos_orb_aux_up(iatom,iorb) = dos_orb_up(iorb)
              dos_orb_aux_dn(iatom,iorb) = dos_orb_dn(iorb)
            end if
          end do

          if (ispin .ne. 2) then
            dos_tot = sum(dos_orb(1:num_orb(in1)))
            charge_atom(iatom) = sum(charge_orb(iatom,1:num_orb(in1)))
            dos_atoms = dos_atoms + dos_tot
            charge_atoms = charge_atoms + charge_atom(iatom)
          end if

          if (ispin .eq. 2) then
            write (f1_up,'(20F10.4)') energy, dos_orb_up(1:num_orb(in1)), &
     &                                  sum(dos_orb_up(1:num_orb(in1))), &
     &                                  sum(charge_orb_up(iatom,1:num_orb(in1)))
            write (f1_dn,'(20F10.4)') energy, dos_orb_dn(1:num_orb(in1)), &
     &                                  sum(dos_orb_dn(1:num_orb(in1))), &
     &                                  sum(charge_orb_dn(iatom,1:num_orb(in1)))
            write (f2_up,'(20F10.4)') energy, &
     &                                  charge_orb_up(iatom,1:num_orb(in1)), &
     &                                  sum(charge_orb_up(iatom,1:num_orb(in1)))
            write (f2_dn,'(20F10.4)') energy, &
     &                                  charge_orb_dn(iatom,1:num_orb(in1)), &
     &                                  sum(charge_orb_dn(iatom,1:num_orb(in1)))

            dos_atoms_up = dos_atoms_up + sum(dos_orb_up(1:num_orb(in1)))
            dos_atoms_dn = dos_atoms_dn + sum(dos_orb_dn(1:num_orb(in1)))
            charge_atoms_up = charge_atoms_up + sum(charge_orb_up(iatom,1:num_orb(in1)))
            charge_atoms_dn = charge_atoms_dn + sum(charge_orb_dn(iatom,1:num_orb(in1)))
          end if

          if (ispin .ne. 2) then
            write (f1,'(20F10.4)') energy, scale*dos_orb(1:num_orb(in1)), scale*dos_tot, scale*charge_atom(iatom)
            write (f2,'(20F10.4)') energy, scale*charge_orb(iatom,1:num_orb(in1)), scale*charge_atom(iatom)
          end if
        end do

        if (ispin .ne. 2) then
          write (fall,'(20F10.4)') energy, scale*dos_atoms, scale*charge_atoms
        else
          write (fall_up,'(20F10.4)') energy, dos_atoms_up, charge_atoms_up
          write (fall_dn,'(20F10.4)') energy, dos_atoms_dn, charge_atoms_dn
        end if

        energy = energy + ener_step
      end do  ! energy loop

! close dos files
      if (ispin .ne. 2) then
        close (unit=fall)
      else
        close (unit=fall_up)
        close (unit=fall_dn)
      end if
      do iatom = natom_beg,natom_end
        if (ispin .ne. 2) then
          close (unit=10+iatom)
          close (unit=10+iatom+natom_end)
        end if
        if (ispin .eq. 2) then
          close (unit=1000+iatom)
          close (unit=2000+iatom)
          close (unit=3000+iatom)
          close (unit=4000+iatom)
        end if
      end do

      if (iwrttip .ge. 1) then
        open(10,file='tip_g_str.inp',status='unknown')
        write (10,*) natom_end-natom_beg+1, natom_end-natom_beg+1
        do iatom = natom_beg, natom_end
          in1 = imass(iatom)
          if (ishiftO .eq. 1) then
            write (10,100) ratom(:,iatom) - shifter(:), in1, num_orb(in1)
          else
            write (10,100) ratom(:,iatom), in1, num_orb(in1)
          endif
        end do
        write (10,*) nssh(1:nspecies)
        do in1 = 1, nspecies
         write (10,*) lssh (1:nssh(in1),in1)
        end do
        write (10,200) ener_tip_bottom, ener_step*nsteps_tip, nsteps_tip
        close (9)
        close (10)
      end if
! Format Statements
! ===========================================================================
100     format (3f16.9, 2x, 2i2) 
200     format (2f16.6, i5) 

      return
  
      end subroutine writeout_dos
