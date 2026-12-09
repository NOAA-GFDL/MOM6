! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction ported from "hybgen" module in Hycom, reproducing
!! the PPM_HYBGEN scheme
!!
!! The "_v1" indicates this is the first version. It extends recon1d_ppm_cw and retains the
!! reconstruction of the PPM_HYBGEN scheme (mom_hybgen_remap.hybgen_ppm_coefs() followed by the
!! OM4-era limiters), and the expressions of f() and average() used by the PPM_HYBGEN scheme (in
!! mom_remapping.average_value_ppoly()), so as to reproduce it bitwise. f() and average() take the
!! form based on the right edge value at x=1/2, and for intervals centered on x=1/2, so they are not
!! reflection symmetric. This implementation is reached with "C_PPM_HYBGEN_V1".
module Recon1d_PPM_hybgen_v1

use numerical_testing_type, only : testing
use Recon1d_PPM_CW, only : PPM_CW
use MOM_hybgen_remap, only : hybgen_ppm_coefs
use PPM_functions, only : PPM_reconstruction

implicit none ; private

public PPM_hybgen_v1

!> PPM reconstruction following "hybgen", reproducing the PPM_HYBGEN scheme
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                 -> recon1d_ppm_cw.dfdx()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_cw.destroy()
!! - set_PCM_cells()       -> recon1d_ppm_cw.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_cw.init()
!! - reconstruct_parent()   -> recon1d_ppm_cw.reconstruct()
type, extends (PPM_CW) :: PPM_hybgen_v1

contains
  !> Implementation of the PPM_hybgen_v1 initialization
  procedure :: init => init
  !> Implementation of the PPM_hybgen_v1 reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PPM_hybgen_v1 average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PPM_hybgen_v1 reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of unit tests for the PPM_hybgen_v1 reconstruction
  procedure :: unit_tests => unit_tests
  !> The fewest cells in a column that PPM_hybgen_v1 can be used for, which is two
  procedure, nopass :: min_cells => two_cells

end type PPM_hybgen_v1

contains

!> Returns the average of a PPM reconstruction between xa and xb [A]
!!
!! This is a copy of the PPM expressions in the OM4-era mom_remapping::average_value_ppoly().
!! It is kept out of line so that it is compiled the same way wherever it is used.
real function average_value_ppm( n0, u0, u_l, u_r, i0, xa, xb)
!DIR$ ATTRIBUTES NOINLINE :: average_value_ppm
  integer,       intent(in)    :: n0     !< Number of cells in source grid
  real,          intent(in)    :: u0(n0) !< Cell means [A]
  real,          intent(in)    :: u_l(n0) !< Left edge values [A]
  real,          intent(in)    :: u_r(n0) !< Right edge values [A]
  integer,       intent(in)    :: i0     !< Source cell index
  real,          intent(in)    :: xa     !< Non-dimensional start position within source cell [nondim]
  real,          intent(in)    :: xb     !< Non-dimensional end position within source cell [nondim]
  ! Local variables
  real :: u_ave                 ! The average value of the polynomial over the specified range [A]
  real :: mx, Ya, Yb, my        ! Various fractional positions [nondim]
  real :: xa2b2ab, Ya2b2ab      ! Sums of squared fractional positions [nondim]
  real :: a_L, a_R, u_c, a_c    ! Values of the polynomial at various locations [A]

  if (xb > xa) then
    mx = 0.5 * ( xa + xb )
    a_L = u_l(i0)
    a_R = u_r(i0)
    u_c = u0(i0)
    a_c = 0.5 * ( ( u_c - a_L ) + ( u_c - a_R ) ) ! a_6 / 6
    if (mx<0.5) then
      xa2b2ab = (xa*xa+xb*xb)+xa*xb
      u_ave = a_L + ( ( a_R - a_L ) * mx &
                      + a_c * ( 3. * ( xb + xa ) - 2.*xa2b2ab ) )
    else
      Ya = 1. - xa
      Yb = 1. - xb
      my = 0.5 * ( Ya + Yb )
      Ya2b2ab = (Ya*Ya+Yb*Yb)+Ya*Yb
      u_ave = a_R  + ( ( a_L - a_R ) * my &
                       + a_c * ( 3. * ( Yb + Ya ) - 2.*Ya2b2ab ) )
    endif
  else ! dh == 0.
    a_L = u_l(i0)
    a_R = u_r(i0)
    u_c = u0(i0)
    a_c = 3. * ( ( u_c - a_L ) + ( u_c - a_R ) ) ! a_6
    Ya = 1. - xa
    if (xa < 0.5) then
      u_ave = a_L + xa * ( ( a_R - a_L ) + a_c * Ya )
    else
      u_ave = a_R + Ya * ( ( a_L - a_R ) + a_c * xa )
    endif
  endif
  average_value_ppm = u_ave

end function average_value_ppm

!> Returns 2, the fewest cells that the hybgen edge-value estimates can use
!!
!! The old-style PPM_HYBGEN scheme only uses this reconstruction for five or more cells, because
!! build_reconstructions_1d() falls back to PCM for one cell, PLM for two or three cells and PPM_H4
!! for four cells. new_recon1d() does likewise, using MPLM_WA_poly (which is PCM for one cell) for
!! up to three cells and PPM_H4_2019 for four cells.
integer function two_cells()

  two_cells = 2

end function two_cells

!> Initialize a 1D PPM_hybgen_v1 reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PPM_hybgen_v1), intent(out) :: this      !< This reconstruction
  integer,              intent(in)  :: n         !< Number of cells in this column
  real, optional,       intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                 !! reconstructions [H]
  logical, optional,    intent(in)  :: check     !< If true, enable some consistency checking

  call this%PPM_CW%init( n, h_neglect=h_neglect, check=check )

  ! Not reflection symmetric because, to reproduce PPM_HYBGEN, f() at x=1/2, and average()
  ! over intervals centered on x=1/2, use the form based on the right edge value
  this%claims_reflection = .false.

end subroutine init

!> Calculate a 1D PPM_hybgen_v1 reconstruction based on h(:) and u(:)
!!
!! This calls the OM4-era routines used by the PPM_HYBGEN scheme, mom_hybgen_remap::hybgen_ppm_coefs()
!! for the initial edge values followed by the limiters in ppm_functions::ppm_reconstruction()
!! (with post-2018 expressions), so that the answers are bitwise identical to
!! REMAPPING_SCHEME="PPM_HYBGEN" even with optimizations that do not preserve the order of
!! arithmetic or that fuse multiplies and adds.
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(PPM_hybgen_v1), intent(inout) :: this !< This reconstruction
  real,                 intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                 intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: ppoly_e(this%n, 2) ! PPM edge values [A]
  real :: ppoly_coef(this%n, 3) ! PPM polynomial coefficients (not used) [A]
  integer :: k, n

  n = this%n

  call hybgen_ppm_coefs(u(1:n), h(1:n), ppoly_e, n, 1, this%h_neglect)
  call PPM_reconstruction( n, h(1:n), u(1:n), ppoly_e, ppoly_coef, this%h_neglect, answer_date=99991231 )

  do k = 1, n
    this%ul(k) = ppoly_e(k, 1)
    this%ur(k) = ppoly_e(k, 2)
    this%u_mean(k) = u(k)
  enddo

end subroutine reconstruct

!> Average between xa and xb for cell k of a PPM_hybgen_v1 reconstruction [A]
!!
!! Calls average_value_ppm(), or the point value f() when xa=xb, and then clamps the result to
!! [min(ul,ur), max(ul,ur)]. This replicates the evaluation and the force_bounds_in_subcell
!! behavior of the equivalent old-style PPM_HYBGEN scheme.
real function average(this, k, xa, xb)
  class(PPM_hybgen_v1), intent(in) :: this !< This reconstruction
  integer,              intent(in) :: k    !< Cell number
  real,                 intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,                 intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: u_lo, u_hi ! Bounds on the sub-cell average given by the edge values [A]

  if (xb > xa) then
    average = average_value_ppm(this%n, this%u_mean, this%ul, this%ur, k, xa, xb)
  else ! For a vanishing interval, use the point value. The expressions in f() are the same as
       ! those used for this case in the OM4-era average_value_ppoly().
    average = this%f(k, xa)
  endif
  u_lo = min(this%ul(k), this%ur(k))
  u_hi = max(this%ul(k), this%ur(k))
  average = max(u_lo, min(u_hi, average))

end function average

!> Value of PPM_hybgen_v1 reconstruction at a point in cell k [A]
!!
!! This retains the form used by the PPM_HYBGEN scheme, which takes the form based on the
!! right edge value at x=1/2.
real function f(this, k, x)
  class(PPM_hybgen_v1), intent(in) :: this !< This reconstruction
  integer,              intent(in) :: k    !< Cell number
  real,                 intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: a6 ! Collela and Woordward curvature parameter [A]
  real :: u_a, u_b ! Two estimate of f [A]
  real :: lmx ! 1 - x [nondim]
  real :: wb ! Weight based on x [nondim]

  du = this%ur(k) - this%ul(k)
  a6 = 3.0 * ( ( this%u_mean(k) - this%ul(k) ) + ( this%u_mean(k) - this%ur(k) ) )
  xc = max( 0., min( 1., x ) )
  lmx = 1.0 - xc

  ! This expression for u_a can overshoot u_r but is good for x<<1
  u_a = this%ul(k) + xc * ( du + a6 * lmx )
  ! This expression for u_b can overshoot u_l but is good for 1-x<<1
  u_b = this%ur(k) + lmx * ( - du + a6 * xc )

  ! Since u_a and u_b are both side-bounded, using weights=0 or 1 will preserve uniformity
  wb = 0.5 + sign(0.5, xc - 0.5 ) ! = 1 @ x=0, = 0 @ x=1
  f = ( ( 1. - wb ) * u_a ) + ( wb * u_b )

end function f

!> Runs PPM_hybgen_v1 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_hybgen_v1), intent(inout) :: this    !< This reconstruction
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

  if (verbose) write(stdout,'(a)') 'PPM_hybgen_v1:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5), ull(5), urr(5) )

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_arr(5, this%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  !   Without PLM extrapolation we get l(2)=2 and r(4)=12 due to PLM=0 in boundary cells. -AJA
  call test%real_arr(5, this%ul, (/1.,1.,5.5,8.5,13./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,5.5,8.5,13.,13./), 'Right edge values')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, this%ul, 'Evaluation on left edge')
  call test%real_arr(5, um, (/1.,4.375,7.,9.625,13./), 'Evaluation in center')
  call test%real_arr(5, ur, this%ur, 'Evaluation on right edge')

  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  ! Most of these values are affected by the PLM boundary cells
  call test%real_arr(5, ul, (/0.,0.,3.,9.,0./), 'dfdx on left edge')
  call test%real_arr(5, um, (/0.,4.5,3.,4.5,0./), 'dfdx in center')
  call test%real_arr(5, ur, (/0.,9.,3.,0.,0./), 'dfdx on right edge')

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  ! Most of these values are affected by the PLM boundary cells
  call test%real_arr(5, um, (/1.,4.84375,7.375,10.28125,13./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_hybgen_v1:unit_tests testing with parabola'

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = (2 i)^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  1, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! cengters:      0.75, 6.75, 18.75, 36.75, 60.75
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, (/1.,1.,12.,27.,61./), 'Return left edge')
  call test%real_arr(5, um, (/1.,7.25,18.75,34.5,61./), 'Return center')
  call test%real_arr(5, ur, (/1.,12.,27.,57.,61./), 'Return right edge')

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
  call test%real_arr(5, ul, (/1.,1.,12.,27.,61./), 'Return left edge')
  call test%real_arr(5, ur, (/1.,12.,27.,57.,61./), 'Return right edge')

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  unit_tests = test%summarize('PPM_hybgen_v1:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_hybgen_v1
!!
!! \section section_recon1d_ppm_hybgen_v1 PPM_hybgen_v1 reconstruction
!!
!! Reproduces the PPM_HYBGEN scheme bitwise, including the expressions of f() and average().

end module Recon1d_PPM_hybgen_v1
