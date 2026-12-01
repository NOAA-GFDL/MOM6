! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with h4 interpolation for edges (2018 version)
!!
!! This implementation of PPM follows White and Adcroft 2008 \cite white2008, with cells
!! resorting to PCM for extrema including first and last cells in column.
!! This scheme differs from Colella and Woodward, 1984 \cite colella1984, in the method
!! of first estimating the fourth-order accurate edge values.
!! This uses numerical expressions that predate a 2019 refactoring.
!! The first and last cells are always limited to PCM.
module Recon1d_PPM_H4_2018

use numerical_testing_type, only : testing
use Recon1d_PPM_H4_2019, only : PPM_H4_2019
use PPM_functions, only : PPM_reconstruction
use regrid_edge_values, only : edge_values_explicit_h4

implicit none ; private

public PPM_H4_2018

!> PPM reconstruction following White and Adcroft, 2008
!!
!! Implemented by extending recon1d_ppm_h4_2019.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_h4_2019.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_h4_2019.average()
!! - f()                    -> recon1d_ppm_h4_2019.f()
!! - dfdx()                 -> recon1d_ppm_h4_2019.dfdx()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_h4_2019.destroy()
!! - set_PCM_cells()       -> recon1d_ppm_h4_2019.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_h4_2019.init()
!! - reconstruct_parent()   -> recon1d_ppm_h4_2019.reconstruct()
type, extends (PPM_H4_2019) :: PPM_H4_2018

contains
  !> Implementation of the PPM_H4_2018 reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PPM_H4_2018 reconstruction
  procedure :: unit_tests => unit_tests

end type PPM_H4_2018

contains

!> Calculate a 1D PPM_H4_2018 reconstruction based on h(:) and u(:)
!!
!! This is the PPM_H4_2019 reconstruction with the expressions that reproduce
!! REMAPPING_SCHEME="PPM_H4" with an answer date before 20190101.
subroutine reconstruct(this, h, u)
  class(PPM_H4_2018), intent(inout) :: this !< This reconstruction
  real,               intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,               intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: ppoly_coef(this%n,3)  ! Polynomial coefficients [A]
  integer :: k, n

  n = this%n

  call edge_values_explicit_h4( n, h(1:n), u(1:n), edge_values, this%h_neglect_edge, &
                                answer_date=20180101 )
  call PPM_reconstruction( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect, &
                           answer_date=20180101 )

  ! Store reconstruction
  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

!> Runs PPM_H4_2018 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_H4_2018), intent(inout) :: this    !< This reconstruction
  logical,            intent(in)    :: verbose !< True, if verbose
  integer,            intent(in)    :: stdout  !< I/O channel for stdout
  integer,            intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'PPM_H4_2018:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5), ull(5), urr(5) )

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,3.,5.,7.,9./) )
  call test%real_arr(5, this%u_mean, (/1.,3.,5.,7.,9./), 'Setting cell values')
  call test%real_arr(5, this%ul, (/1.,2.,4.,6.,9./), 'Left edge values', robits=2)
  call test%real_arr(5, this%ur, (/1.,4.,6.,8.,9./), 'Right edge values', robits=1)
  do k = 1, 5
    um(k) = this%u_mean(k)
  enddo
  call test%real_arr(5, um, (/1.,3.,5.,7.,9./), 'Return cell mean')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, this%ul, 'Evaluation on left edge')
  call test%real_arr(5, um, (/1.,3.,5.,7.,9./), 'Evaluation in center')
  call test%real_arr(5, ur, this%ur, 'Evaluation on right edge')

  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(5, ul, (/0.,2.,2.,2.,0./), 'dfdx on left edge', robits=4)
  call test%real_arr(5, um, (/0.,2.,2.,2.,0./), 'dfdx in center', robits=2)
  call test%real_arr(5, ur, (/0.,2.,2.,2.,0./), 'dfdx on right edge', robits=6)

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  call test%real_arr(5, um, (/1.,3.25,5.25,7.25,9./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_H4_2018:unit_tests testing with parabola'

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ]    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call this%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, (/1.,3.,12.,27.,61./), 'Return left edge', robits=2)
  call test%real_arr(5, ur, (/1.,12.,27.,48.,61./), 'Return right edge', robits=1)

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  unit_tests = test%summarize('PPM_H4_2018:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_h4_2018
!!

end module Recon1d_PPM_H4_2018
