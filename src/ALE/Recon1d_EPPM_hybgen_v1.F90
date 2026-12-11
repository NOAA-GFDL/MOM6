! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction ported from "hybgen" module in Hycom, with
!! extrapolation in the first and last cells, reproducing the PPM_HYBGEN scheme with boundary
!! extrapolation
!!
!! This extends PPM_hybgen_v1 by extrapolating in the first and last cells, using the same routine
!! as the OM4-era PPM schemes with boundary extrapolation, so as to reproduce PPM_HYBGEN with
!! REMAP_BOUNDARY_EXTRAP=True bitwise.
module Recon1d_EPPM_hybgen_v1

use numerical_testing_type, only : testing
use Recon1d_PPM_hybgen_v1, only : PPM_hybgen_v1
use MOM_hybgen_remap, only : hybgen_ppm_coefs
use PPM_functions, only : PPM_reconstruction, PPM_boundary_extrapolation

implicit none ; private

public EPPM_hybgen_v1

!> PPM reconstruction following "hybgen", with extrapolation in the boundary cells, reproducing
!! the PPM_HYBGEN scheme with boundary extrapolation
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_hybgen_v1.average()
!! - f()                    -> recon1d_ppm_hybgen_v1.f()
!! - dfdx()                 -> recon1d_ppm_hybgen_v1          -> recon1d_ppm_cw.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_hybgen_v1          -> recon1d_ppm_cw.destroy()
!! - set_PCM_cells()        -> recon1d_ppm_hybgen_v1          -> recon1d_ppm_cw.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_hybgen_v1          -> recon1d_ppm_cw.init()
!! - reconstruct_parent()   -> recon1d_ppm_hybgen_v1          -> recon1d_ppm_cw.reconstruct()
!! - min_cells()            -> recon1d_ppm_hybgen_v1.two_cells()
type, extends (PPM_hybgen_v1) :: EPPM_hybgen_v1

contains
  !> Implementation of the EPPM_hybgen_v1 initialization
  procedure :: init => init
  !> Implementation of the EPPM_hybgen_v1 reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EPPM_hybgen_v1 reconstruction
  procedure :: unit_tests => unit_tests

end type EPPM_hybgen_v1

contains

!> Initialize a 1D EPPM_hybgen_v1 reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(EPPM_hybgen_v1), intent(out) :: this      !< This reconstruction
  integer,               intent(in)  :: n         !< Number of cells in this column
  real, optional,        intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                  !! reconstructions [H]
  logical, optional,     intent(in)  :: check     !< If true, enable some consistency checking

  call this%PPM_hybgen_v1%init( n, h_neglect=h_neglect, check=check )

  ! The extrapolated first and last cells are only monotonic, and their edge values only
  ! ordered, to within round-off, so they are not checked, as for the OM4-era schemes in
  ! check_reconstructions_1d()
  this%check_end_cells = .false.

end subroutine init

!> Calculate a 1D EPPM_hybgen_v1 reconstruction based on h(:) and u(:)
!!
!! This is the PPM_hybgen_v1 reconstruction followed by the same boundary extrapolation routine as
!! the OM4-era PPM schemes (ppm_functions::ppm_boundary_extrapolation()), so that the answers are
!! bitwise identical to REMAPPING_SCHEME="PPM_HYBGEN" with boundary extrapolation. The calls made
!! by PPM_hybgen_v1%reconstruct() are repeated here, rather than calling reconstruct_parent(),
!! because the extrapolation needs the polynomial coefficients, which PPM_hybgen_v1 does not store.
subroutine reconstruct(this, h, u)
  class(EPPM_hybgen_v1), intent(inout) :: this !< This reconstruction
  real,                  intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                  intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: ppoly_e(this%n, 2) ! PPM edge values [A]
  real :: ppoly_coef(this%n, 3) ! PPM polynomial coefficients [A]
  integer :: k, n

  n = this%n

  call hybgen_ppm_coefs(u(1:n), h(1:n), ppoly_e, n, 1, this%h_neglect)
  call PPM_reconstruction( n, h(1:n), u(1:n), ppoly_e, ppoly_coef, this%h_neglect, answer_date=99991231 )
  call PPM_boundary_extrapolation( n, h(1:n), u(1:n), ppoly_e, ppoly_coef, this%h_neglect )

  do k = 1, n
    this%ul(k) = ppoly_e(k, 1)
    this%ur(k) = ppoly_e(k, 2)
    this%u_mean(k) = u(k)
  enddo

end subroutine reconstruct

!> Runs EPPM_hybgen_v1 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EPPM_hybgen_v1), intent(inout) :: this    !< This reconstruction
  logical,               intent(in)    :: verbose !< True, if verbose
  integer,               intent(in)    :: stdout  !< I/O channel for stdout
  integer,               intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'EPPM_hybgen_v1:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5) )

  ! Straight line, f(x) = (3x-1)/2 , or  f(K) = 3*K - 1/2
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_arr(5, this%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  ! hybgen_ppm_coefs() sets l(2)=u(1)=1 and r(4)=u(5)=13 next to the boundary cells, so the slopes
  ! extrapolated into the boundary cells are limited to zero and they remain PCM, as in PPM_hybgen_v1
  call test%real_arr(5, this%ul, (/1.,1.,5.5,8.5,13./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,5.5,8.5,13.,13./), 'Right edge values')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, this%ul, 'Evaluation on left edge')
  call test%real_arr(5, ur, this%ur, 'Evaluation on right edge')

  call this%destroy()
  deallocate( um, ul, ur )

  unit_tests = test%summarize('EPPM_hybgen_v1:unit_tests')

end function unit_tests

end module Recon1d_EPPM_hybgen_v1
