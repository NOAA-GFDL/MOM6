! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with h4 interpolation for edges and extrapolation
!! in the first and last cells
!!
!! This extends PPM_H4_2019 by extrapolating in the first and last cells, which are otherwise PCM,
!! using the same routine as the OM4-era PPM schemes with boundary extrapolation.
!!
!! This reproduces the OM4-era PPM_H4 scheme with boundary extrapolation (REMAP_BOUNDARY_EXTRAP=True)
!! and an answer date of 20190101 or later. It requires at least four cells (see min_cells()).
module Recon1d_EPPM_H4_2019

use numerical_testing_type, only : testing
use PPM_functions, only : PPM_reconstruction, PPM_boundary_extrapolation
use regrid_edge_values, only : edge_values_explicit_h4
use Recon1d_PPM_H4_2019, only : PPM_H4_2019

implicit none ; private

public EPPM_H4_2019

!> PPM reconstruction following White and Adcroft, 2008, with extrapolation in the boundary cells
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_h4_2019.average()
!! - f()                    -> recon1d_ppm_h4_2019.f()
!! - dfdx()                 -> recon1d_ppm_h4_2019.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_h4_2019.destroy()
!! - set_PCM_cells()        -> recon1d_ppm_h4_2019.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_h4_2019.init()
!! - reconstruct_parent()   -> recon1d_ppm_h4_2019.reconstruct()
!! - min_cells()            -> recon1d_ppm_h4_2019.four_cells()
type, extends (PPM_H4_2019) :: EPPM_H4_2019

contains
  !> Implementation of the EPPM_H4_2019 initialization
  procedure :: init => init
  !> Implementation of the EPPM_H4_2019 reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EPPM_H4_2019 reconstruction
  procedure :: unit_tests => unit_tests

end type EPPM_H4_2019

contains

!> Initialize a 1D EPPM_H4_2019 reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(EPPM_H4_2019), intent(out) :: this      !< This reconstruction
  integer,             intent(in)  :: n         !< Number of cells in this column
  real, optional,      intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                !! reconstructions [H]
  logical, optional,   intent(in)  :: check     !< If true, enable some consistency checking

  call this%PPM_H4_2019%init( n, h_neglect=h_neglect, check=check )

  ! The extrapolated first and last cells are only monotonic, and their edge values only
  ! ordered, to within round-off, so they are not checked, as for the OM4-era schemes in
  ! check_reconstructions_1d()
  this%check_end_cells = .false.

end subroutine init

!> Calculate a 1D EPPM_H4_2019 reconstruction based on h(:) and u(:)
!!
!! This is the PPM_H4_2019 reconstruction followed by the same boundary extrapolation routine as
!! the OM4-era PPM schemes (ppm_functions::ppm_boundary_extrapolation()), so that the answers are
!! bitwise identical to REMAPPING_SCHEME="PPM_H4" with boundary extrapolation. The calls made by
!! PPM_H4_2019%reconstruct() are repeated here, rather than calling reconstruct_parent(), because
!! the extrapolation needs the polynomial coefficients, which PPM_H4_2019 does not store.
subroutine reconstruct(this, h, u)
  class(EPPM_H4_2019), intent(inout) :: this !< This reconstruction
  real,                intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: ppoly_coef(this%n,3)  ! Polynomial coefficients [A]
  integer :: k, n

  n = this%n

  call edge_values_explicit_h4( n, h(1:n), u(1:n), edge_values, this%h_neglect_edge, &
                                answer_date=20190101 )
  call PPM_reconstruction( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect, &
                           answer_date=20190101 )
  call PPM_boundary_extrapolation( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect )

  ! Store reconstruction
  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

!> Runs EPPM_H4_2019 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EPPM_H4_2019), intent(inout) :: this    !< This reconstruction
  logical,             intent(in)    :: verbose !< True, if verbose
  integer,             intent(in)    :: stdout  !< I/O channel for stdout
  integer,             intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'EPPM_H4_2019:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5) )

  ! Straight line, f(x) = x + 2 , or  f(K) = 2*K + 2, which is extrapolated into the first and last cells
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/3.,5.,7.,9.,11./) )
  call test%real_arr(5, this%u_mean, (/3.,5.,7.,9.,11./), 'Setting cell values')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, (/2.,4.,6.,8.,10./), 'Evaluation on left edge', robits=16)
  call test%real_arr(5, um, (/3.,5.,7.,9.,11./), 'Evaluation in center', robits=16)
  call test%real_arr(5, ur, (/4.,6.,8.,10.,12./), 'Evaluation on right edge', robits=16)

  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(5, ul, (/2.,2.,2.,2.,2./), 'dfdx on left edge', robits=32)
  call test%real_arr(5, um, (/2.,2.,2.,2.,2./), 'dfdx in center', robits=32)
  call test%real_arr(5, ur, (/2.,2.,2.,2.,2./), 'dfdx on right edge', robits=32)

  call this%destroy()
  deallocate( um, ul, ur )

  unit_tests = test%summarize('EPPM_H4_2019:unit_tests')

end function unit_tests

end module Recon1d_EPPM_H4_2019
