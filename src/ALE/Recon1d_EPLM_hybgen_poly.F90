! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction ported from "hybgen" module in Hycom, with
!! extrapolation in the first and last cells, reproducing the PLM_HYBGEN scheme with boundary
!! extrapolation
!!
!! This extends PLM_hybgen_poly by extrapolating in the first and last cells, using the same routine
!! as the OM4-era PLM schemes with boundary extrapolation, so as to reproduce PLM_HYBGEN with
!! REMAP_BOUNDARY_EXTRAP=True bitwise.
module Recon1d_EPLM_hybgen_poly

use numerical_testing_type, only : testing
use Recon1d_PLM_hybgen_poly, only : PLM_hybgen_poly
use PLM_functions, only : PLM_boundary_extrapolation

implicit none ; private

public EPLM_hybgen_poly

!> PLM reconstruction following "hybgen", with extrapolation in the boundary cells, reproducing
!! the PLM_HYBGEN scheme with boundary extrapolation
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_plm_hybgen_poly.average()
!! - f()                    -> recon1d_plm_hybgen_poly.f()
!! - dfdx()                 -> recon1d_plm_hybgen_poly        -> recon1d_plm_hybgen.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm_hybgen_poly        -> recon1d_plm_hybgen.destroy()
!! - set_PCM_cells()        -> recon1d_plm_hybgen_poly        -> recon1d_plm_hybgen.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_plm_hybgen_poly        -> recon1d_plm_hybgen.init()
!! - reconstruct_parent()   -> recon1d_plm_hybgen_poly.reconstruct()
type, extends (PLM_hybgen_poly) :: EPLM_hybgen_poly

contains
  !> Implementation of the EPLM_hybgen_poly initialization
  procedure :: init => init
  !> Implementation of the EPLM_hybgen_poly reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EPLM_hybgen_poly reconstruction
  procedure :: unit_tests => unit_tests

end type EPLM_hybgen_poly

contains

!> Initialize a 1D EPLM_hybgen_poly reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(EPLM_hybgen_poly), intent(out) :: this      !< This reconstruction
  integer,                 intent(in)  :: n         !< Number of cells in this column
  real, optional,          intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                    !! reconstructions [H]
  logical, optional,       intent(in)  :: check     !< If true, enable some consistency checking

  call this%PLM_hybgen_poly%init( n, h_neglect=h_neglect, check=check )

  ! The extrapolation into the first and last cells uses the cell means rather than the edge
  ! values, so is not consistent with their neighbors
  this%check_end_cells = .false.

end subroutine init

!> Calculate a 1D EPLM_hybgen_poly reconstruction based on h(:) and u(:)
!!
!! This is the PLM_hybgen_poly reconstruction followed by the same boundary extrapolation routine
!! as the OM4-era PLM schemes (plm_functions::plm_boundary_extrapolation()), so that the answers
!! are bitwise identical to REMAPPING_SCHEME="PLM_HYBGEN" with boundary extrapolation. The slopes
!! of the first and last cells are replaced by the differences of their extrapolated edge values,
!! as the polynomial coefficients used by the OM4-era scheme are.
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(EPLM_hybgen_poly), intent(inout) :: this !< This reconstruction
  real,                    intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                    intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: poly_coef(this%n,2) ! Polynomial coefficients [A]
  integer :: k, n

  ! Use parent (PLM_hybgen_poly) reconstruction
  call this%reconstruct_parent(h, u)

  n = this%n
  if (n == 1) return ! A single cell is PCM, as for the OM4-era PLM_HYBGEN with extrapolation

  do k = 1, n
    edge_values(k,1) = this%ul(k)
    edge_values(k,2) = this%ur(k)
    poly_coef(k,1) = this%ul(k)
    poly_coef(k,2) = this%slp(k)
  enddo
  call PLM_boundary_extrapolation( n, h(1:n), u(1:n), edge_values, poly_coef, this%h_neglect )
  this%ul(1) = edge_values(1,1)
  this%ur(1) = edge_values(1,2)
  this%slp(1) = poly_coef(1,2)
  this%ul(n) = edge_values(n,1)
  this%ur(n) = edge_values(n,2)
  this%slp(n) = poly_coef(n,2)

end subroutine reconstruct

!> Runs EPLM_hybgen_poly reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EPLM_hybgen_poly), intent(inout) :: this    !< This reconstruction
  logical,                 intent(in)    :: verbose !< True, if verbose
  integer,                 intent(in)    :: stdout  !< I/O channel for stdout
  integer,                 intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  call this%init(4)
  call test%test( this%n /= 4, 'Setting number of levels')
  allocate( um(4), ul(4), ur(4) )

  ! A linear profile is reconstructed exactly, including in the extrapolated boundary cells
  call this%reconstruct( (/2.,2.,2.,2./), (/1.,3.,5.,7./) )
  call test%real_arr(4, this%u_mean, (/1.,3.,5.,7./), 'Setting cell values')

  do k = 1, 4
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(4, ul, (/0.,2.,4.,6./), 'Evaluation on left edge')
  call test%real_arr(4, um, (/1.,3.,5.,7./), 'Evaluation in center')
  call test%real_arr(4, ur, (/2.,4.,6.,8./), 'Evaluation on right edge')

  do k = 1, 4
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(4, um, (/1.25,3.25,5.25,7.25/), 'Return interval average')

  ! A local extremum in the first cell is flattened by hybgen but extrapolated here
  call this%reconstruct( (/1.,1.,1.,1./), (/2.,1.,2.,3./) )
  call test%real_arr(2, (/this%f(1, 0.), this%f(1, 1.)/), (/2.5,1.5/), 'Extrapolated first cell')
  call test%real_arr(2, (/this%f(4, 0.), this%f(4, 1.)/), (/2.5,3.5/), 'Extrapolated last cell')

  unit_tests = test%summarize('EPLM_hybgen_poly:unit_tests')

end function unit_tests

!> \namespace recon1d_eplm_hybgen_poly
!!

end module Recon1d_EPLM_hybgen_poly
