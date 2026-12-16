! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction following Colella and Woodward, 1984, with PCM
!! in vanished layers
!!
!! This scheme is named for the hybgen_ppm_coefs() function ported from Hycom to the mom_hybgen_remap
!! module (reached with "PPM_HYBGEN"), which uses PCM for vanished layers. This implementation
!! (reached with "C_PPM_HYBGEN") is the recon1d_ppm_cw reconstruction (reached with "C_PPM_CW") with
!! PCM then used in vanished layers, i.e. layers with h <= h_neglect. It differs from "PPM_HYBGEN"
!! beyond round off in the second and penultimate cells, because recon1d_ppm_cw extrapolates the
!! slopes of the boundary cells from the interior whereas hybgen_ppm_coefs() uses zero slopes, and
!! next to vanished layers, because hybgen_ppm_coefs() also uses zero slopes in vanished layers when
!! estimating the edge values of their neighbors.
!!
!! The first version, recon1d_ppm_hybgen_v1 (reached with "C_PPM_HYBGEN_V1"), retains the
!! algorithm and expressions of "PPM_HYBGEN" so as to reproduce it bitwise.
module Recon1d_PPM_hybgen

use numerical_testing_type, only : testing
use Recon1d_PPM_CW, only : PPM_CW

implicit none ; private

public PPM_hybgen

!> PPM reconstruction following Colella and Woodward, 1984, with PCM in vanished layers
!!
!! Implemented by extending recon1d_ppm_cw.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_cw.average()
!! - f()                    -> recon1d_ppm_cw.f()
!! - dfdx()                 -> recon1d_ppm_cw.dfdx()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_cw.destroy()
!! - set_PCM_cells()       -> recon1d_ppm_cw.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> recon1d_ppm_cw.reconstruct()
type, extends (PPM_CW) :: PPM_hybgen

contains
  !> Implementation of the PPM_hybgen reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PPM_hybgen reconstruction
  procedure :: unit_tests => unit_tests

end type PPM_hybgen

contains

!> Calculate a 1D PPM_hybgen reconstruction based on h(:) and u(:)
!!
!! This is the PPM_CW reconstruction with PCM used in vanished layers (h <= h_neglect).
subroutine reconstruct(this, h, u)
  class(PPM_hybgen), intent(inout) :: this !< This reconstruction
  real,              intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,              intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  call this%reconstruct_parent(h, u)

  do k = 1, this%n
    if (h(k) <= this%h_neglect) then ! Vanished layers use PCM
      this%ul(k) = u(k)
      this%ur(k) = u(k)
    endif
  enddo

end subroutine reconstruct

!> Runs PPM_hybgen reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_hybgen), intent(inout) :: this    !< This reconstruction
  logical,           intent(in)    :: verbose !< True, if verbose
  integer,           intent(in)    :: stdout  !< I/O channel for stdout
  integer,           intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5) )

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_arr(5, this%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  ! Without vanished layers this is the PPM_CW reconstruction, with PCM in the boundary cells
  call test%real_arr(5, this%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(5, um, (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with parabola'

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, (/1.,3.,12.,27.,61./), 'Return left edge')
  call test%real_arr(5, um, (/1.,6.75,18.75,36.75,61./), 'Return center')
  call test%real_arr(5, ur, (/1.,12.,27.,48.,61./), 'Return right edge')

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with a vanished layer'

  ! The straight line above with the middle layer vanished, which is then PCM
  call this%reconstruct( (/2.,2.,0.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_scalar( this%ul(3), 7., 'Left edge of vanished layer')
  call test%real_scalar( this%ur(3), 7., 'Right edge of vanished layer')

  call this%destroy()
  deallocate( um, ul, ur )

  unit_tests = test%summarize('PPM_hybgen:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_hybgen
!!

end module Recon1d_PPM_hybgen
