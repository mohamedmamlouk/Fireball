        module density

!$ volatile bbnkre, bbnkim, blowim, blowre, cape, rho

! These arrays contain the coefficients to calculate the density matrix
! and the Lowdin charges:
         real, dimension (:, :, :), allocatable :: bbnkre
         real, dimension (:, :, :), allocatable :: bbnkim
         real, dimension (:, :, :), allocatable :: blowim
         real, dimension (:, :, :), allocatable :: blowre
         real, dimension (:, :), allocatable :: eigen_k
! Spin-resolved eigenvalues for optional double-diagonalization (S1 mode)
         real, dimension (:, :), allocatable :: eigen_up_k
         real, dimension (:, :), allocatable :: eigen_dn_k
         ! Spin-resolved eigenvectors (AO basis) for LSDA-ready densities
         ! These mirror bbnkre/bbnkim but for each spin channel separately
         real, dimension (:, :, :), allocatable :: bbnkre_up
         real, dimension (:, :, :), allocatable :: bbnkim_up
         real, dimension (:, :, :), allocatable :: bbnkre_dn
         real, dimension (:, :, :), allocatable :: bbnkim_dn
         ! Spin-resolved Lowdin-transformed eigenvectors (S^{1/2}C) per channel
         real, dimension (:, :, :), allocatable :: blowre_up
         real, dimension (:, :, :), allocatable :: blowim_up
         real, dimension (:, :, :), allocatable :: blowre_dn
         real, dimension (:, :, :), allocatable :: blowim_dn

! These arrays store the densities.
         real, dimension (:, :, :, :), allocatable :: cape
         real, dimension (:, :, :, :), allocatable :: rho
         ! Spin-resolved AO density matrices (used when ispin>0)
         real, dimension (:, :, :, :), allocatable :: rho_up
         real, dimension (:, :, :, :), allocatable :: rho_dn
         
         real, dimension (:, :, :, :), allocatable :: rhoPP

! These arrays store the densities in excited state.
         real, dimension (:, :, :, :), allocatable :: cape_es
         real, dimension (:, :, :, :), allocatable :: rho_es
         real, dimension (:, :, :, :), allocatable :: rhoPP_es

! jel-grid
         real, dimension (:, :), allocatable :: rhoA
         real, dimension (:, :, :, :), allocatable :: rho_old
! end jel-grid

! These arrays store stuff related to the average density.
! Used in the OLSXC exchange-correlation interactions.
         real, dimension (:, :, :), allocatable :: rho_on
         real, dimension (:, :, :), allocatable :: rhoi_on
         real, dimension (:, :, :, :), allocatable :: rho_off
         real, dimension (:, :, :, :), allocatable :: rhoij_off
         real, dimension (:, :, :), allocatable :: arho_on
         real, dimension (:, :, :), allocatable :: arhoi_on
         real, dimension (:, :, :, :), allocatable :: arho_off
         real, dimension (:, :, :, :), allocatable :: arhoij_off
! JOM-nonadiabatic
         real, dimension ( :, :), allocatable :: foccupy_na
         integer, dimension ( :, :), allocatable :: ioccupy_na
! VLADA-nonadiabatic & cdft-mdet
         real, dimension (:, :, :), allocatable :: bbnkre_o 
         real, dimension (:, :, :), allocatable :: blowre_o  
         real, dimension (:, :, :), allocatable :: blowre_hist
         real, dimension ( :, :), allocatable :: foccupy_wr_gs    
         real, dimension ( :, :), allocatable :: foccupy_wr_gs_check  
         real, dimension ( :, :), allocatable :: foccupy_wr_proj
         real, dimension ( :, :), allocatable :: foccupy_na_o
         integer, dimension ( :, :), allocatable :: ioccupy_na_o
       end module density
