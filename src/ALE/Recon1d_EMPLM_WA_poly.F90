! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Extrapolated-Monotonized Piecewise Linear Method 1D reconstruction
!!
!! This extends MPLM_poly, following White and Adcroft, 2008 \cite white2008, by extraplating for the slopes of the
!! first and last cells. This extrapolation is used by White et al., 2009, during grid-generation.
!!
!! This stores and evaluates the reconstruction using a polynomial representation which is not preferred
!! but was the form used in OM4.
module Recon1d_EMPLM_WA_poly

use numerical_testing_type, only : testing
use Recon1d_MPLM_WA_poly, only : MPLM_WA_poly
use PLM_functions, only : PLM_boundary_extrapolation

implicit none ; private

public EMPLM_WA_poly

!> Extrapolation Limited Monotonic PLM reconstruction following White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()          -> recon1d_mplm_wa_poly.reconstruct()
!! - average()              -> recon1d_mplm_wa_poly.average()
!! - f()                    -> recon1d_mplm_wa_poly           -> recon1d_mplm_wa -> recon1d_plm_cw.f()
!! - dfdx()                 -> recon1d_mplm_wa_poly           -> recon1d_mplm_wa -> recon1d_plm_cw.dfdx()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_mplm_wa_poly           -> recon1d_mplm_wa -> recon1d_plm_cw.destroy()
!! - remap_to_sub_grid()       *locally defined
!! - init_parent()          -> recon1d_mplm_wa_poly           -> recon1d_mplm_wa.init()
!! - reconstruct_parent()   -> recon1d_mplm_wa_poly           -> recon1d_mplm_wa.reconstruct()
type, extends (MPLM_WA_poly) :: EMPLM_WA_poly

contains
  !> Implementation of the EMPLM_WA_poly initialization
  procedure :: init => init
  !> Implementation of the EMPLM_WA_poly reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EMPLM_WA_poly reconstruction
  procedure :: unit_tests => unit_tests
  !> The fewest cells in a column that EMPLM_WA_poly can be used for, which is two
  procedure, nopass :: min_cells => two_cells

end type EMPLM_WA_poly

contains

!> Initialize a 1D EMPLM_WA_poly reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(EMPLM_WA_poly), intent(out) :: this      !< This reconstruction
  integer,              intent(in)  :: n         !< Number of cells in this column
  real, optional,       intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional,    intent(in)  :: check     !< If true, enable some consistency checking

  call this%MPLM_WA_poly%init( n, h_neglect=h_neglect, check=check )

  ! Not checked because the random-column consistency test (formerly in MOM_remapping) fails in
  ! the presence of vanished layers, e.g. intel/2023.2.0 on gaea at iter=26
  this%check_edges_bounded = .false.

  ! The OM4-era extrapolation into the first and last cells uses the cell means rather than
  ! the edge values, so is not consistent with their neighbors
  this%check_end_cells = .false.

end subroutine init

!> Returns 2, the fewest cells that EMPLM_WA_poly can be used for
integer function two_cells()

  two_cells = 2

end function two_cells

!> Calculate a 1D EMPLM_WA_poly reconstruction based on h(:) and u(:)
!!
!! This uses the MPLM_WA_poly reconstruction and then the same boundary extrapolation routine as
!! the OM4-era PLM scheme (plm_functions::plm_boundary_extrapolation(), which is also used for
!! regridding), so that the answers are bitwise identical to REMAPPING_SCHEME="PLM" with
!! boundary extrapolation even with optimizations that do not preserve the order of arithmetic.
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(EMPLM_WA_poly), intent(inout) :: this !< This reconstruction
  real,                 intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                 intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  integer :: k, n

  ! Use parent (MPLM_WA) reconstruction
  call this%reconstruct_parent(h, u)

  n = this%n

  do k = 1, n
    edge_values(k,1) = this%ul(k)
    edge_values(k,2) = this%ur(k)
  enddo
  call PLM_boundary_extrapolation( n, h(1:n), u(1:n), edge_values, this%poly_coef, this%h_neglect )
  this%ul(1) = edge_values(1,1)
  this%ur(1) = edge_values(1,2)
  this%ul(n) = edge_values(n,1)
  this%ur(n) = edge_values(n,2)

end subroutine reconstruct


!> Runs PLM reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EMPLM_WA_poly), intent(inout) :: this    !< This reconstruction
  logical,              intent(in)    :: verbose !< True, if verbose
  integer,              intent(in)    :: stdout  !< I/O channel for stdout
  integer,              intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  call this%init(3)
  call test%test( this%n /= 3, 'Setting number of levels')
  allocate( um(3), ul(3), ur(3), ull(3), urr(3) )

  call this%reconstruct( (/2.,2.,2./), (/1.,3.,5./) )
  call test%real_arr(3, this%u_mean, (/1.,3.,5./), 'Setting cell values')

  do k = 1, 3
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(3, ul, (/0.,2.,4./), 'Evaluation on left edge')
  call test%real_arr(3, um, (/1.,3.,5./), 'Evaluation in center')
  call test%real_arr(3, ur, (/2.,4.,6./), 'Evaluation on right edge')

  do k = 1, 3
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(3, ul, (/2.,2.,2./), 'dfdx on left edge')
  call test%real_arr(3, um, (/2.,2.,2./), 'dfdx in center')
  call test%real_arr(3, ur, (/2.,2.,2./), 'dfdx on right edge')

  do k = 1, 3
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.25,3.25,5.25/), 'Return interval average')

  unit_tests = test%summarize('EMPLM_WA_poly:unit_tests')

end function unit_tests

!> \namespace recon1d_emplm_wa_poly
!!

end module Recon1d_EMPLM_WA_poly
