! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with h4 interpolation for edges
!!
!! This implementation of PPM follows White and Adcroft 2008 \cite white2008, with cells
!! resorting to PCM for extrema including first and last cells in column.
!! This scheme differs from Colella and Woodward, 1984 \cite colella1984, in the method
!! of first estimating the fourth-order accurate edge values.
!! This uses numerical expressions refactored at the beginning of 2019.
!! The first and last cells are always limited to PCM.
module Recon1d_PPM_H4_2019

use numerical_testing_type, only : testing
use Recon1d_PPM, only : PPM
use PPM_functions, only : PPM_reconstruction
use regrid_edge_values, only : edge_values_explicit_h4

implicit none ; private

public PPM_H4_2019

!> PPM reconstruction following White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                    *locally defined
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()                 *locally defined
!! - set_PCM_cells()           *locally defined
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PPM) :: PPM_H4_2019

contains
  !> Implementation of the PPM_H4_2019 initialization
  procedure :: init => init
  !> Implementation of the PPM_H4_2019 reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PPM_H4_2019 average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PPM_H4_2019 reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of the derivative of the PPM_H4_2019 reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Implementation of deallocation for PPM_H4_2019
  procedure :: destroy => destroy
  !> Implementation of setting PCM in indicated cells of the PPM_H4_2019 reconstruction
  procedure :: set_PCM_cells => set_PCM_cells
  !> The fewest cells in a column that PPM_H4_2019 can be used for, which is four
  procedure, nopass :: min_cells => four_cells
  !> Implementation of unit tests for the PPM_H4_2019 reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PPM_H4_2019

contains

!> Returns 4, the fewest cells that the h4 edge-value estimates can use
integer function four_cells()

  four_cells = 4

end function four_cells

!> Initialize a 1D PPM_H4_2019 reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PPM_H4_2019),     intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  this%n = n

  allocate( this%u_mean(n) )
  allocate( this%ul(n) )
  allocate( this%ur(n) )

  this%h_neglect = tiny( this%u_mean(1) )
  if (present(h_neglect)) this%h_neglect = h_neglect
  this%h_neglect_edge = this%h_neglect ! new_recon1d() can set this to a different value
  this%check = .false.
  if (present(check)) this%check = check

  ! Not reflection symmetric because, to reproduce PPM_H4, f() at x=1/2, and
  ! average() over intervals centered on x=1/2, use the form based on the right edge value
  this%claims_reflection = .false.

  this%is_initialized = .true.

end subroutine init

!> Calculate a 1D PPM_H4_2019 reconstructions based on h(:) and u(:)
!!
!! This calls the OM4-era edge-value and limiter routines used by REMAPPING_SCHEME="PPM_H4"
!! (regrid_edge_values::edge_values_explicit_h4() and ppm_functions::ppm_reconstruction()),
!! so that the answers are bitwise identical to the OM4-era scheme even with optimizations that
!! do not preserve the order of arithmetic.
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(PPM_H4_2019), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: ppoly_coef(this%n,3)  ! Polynomial coefficients [A]
  integer :: k, n

  n = this%n

  call edge_values_explicit_h4( n, h(1:n), u(1:n), edge_values, this%h_neglect_edge, &
                                answer_date=20190101 )
  call PPM_reconstruction( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect, &
                           answer_date=20190101 )

  ! Store reconstruction
  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

!> Value of PPM_H4_2019 reconstruction at a point in cell k [A]
real function f(this, k, x)
  class(PPM_H4_2019), intent(in) :: this !< This reconstruction
  integer,            intent(in) :: k    !< Cell number
  real,               intent(in) :: x    !< Non-dimensional position within element [nondim]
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

!> Derivative of PPM_H4_2019 reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PPM_H4_2019), intent(in) :: this !< This reconstruction
  integer,            intent(in) :: k    !< Cell number
  real,               intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: a6 ! Collela and Woordward curvature parameter [A]

  du = this%ur(k) - this%ul(k)
  a6 = 3.0 * ( ( this%u_mean(k) - this%ul(k) ) + ( this%u_mean(k) - this%ur(k) ) )
  xc = max( 0., min( 1., x ) )

  dfdx = du + a6 * ( 2.0 * xc - 1.0 )

end function dfdx

!> Average between xa and xb for cell k of a 1D PPM reconstruction [A]
real function average(this, k, xa, xb)
  class(PPM_H4_2019), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,          intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: xapxb                 ! A sum of fracional positions [nondim]
  real :: mx, Ya, Yb, my        ! Various fractional positions [nondim]
  real :: u_a, u_b ! Values at xa and xb [A]
  real :: xa2pxb2,  xa2b2ab, Ya2b2ab  ! Sums of squared fractional positions [nondim]
  real :: a_L, a_R, u_c, a_c    ! Values of the polynomial at various locations [A]

  if (xb <= xa) then
    ! For a vanishing interval, use the point value. The expressions in f() are the same as
    ! those used for this case in the OM4-era average_value_ppoly().
    average = this%f(k, xa)
    return
  endif

  mx = 0.5 * ( xa + xb )
  a_L = this%ul(k)
  a_R = this%ur(k)
  u_c = this%u_mean(k)
  a_c = 0.5 * ( ( u_c - a_L ) + ( u_c - a_R ) ) ! a_6 / 6
  if (mx<0.5) then
    ! This integration of the PPM reconstruction is expressed in distances from the left edge
    xa2b2ab = (xa*xa+xb*xb)+xa*xb
    average = a_L + ( ( a_R - a_L ) * mx &
                    + a_c * ( 3. * ( xb + xa ) - 2.*xa2b2ab ) )
  else
    ! This integration of the PPM reconstruction is expressed in distances from the right edge
    Ya = 1. - xa
    Yb = 1. - xb
    my = 0.5 * ( Ya + Yb )
    Ya2b2ab = (Ya*Ya+Yb*Yb)+Ya*Yb
    average = a_R  + ( ( a_L - a_R ) * my &
                     + a_c * ( 3. * ( Yb + Ya ) - 2.*Ya2b2ab ) )
  endif

end function average

!> Deallocate the PPM_H4_2019 reconstruction
subroutine destroy(this)
  class(PPM_H4_2019), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean, this%ul, this%ur )

end subroutine destroy

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(PPM_H4_2019), intent(inout) :: this        !< This reconstruction
  logical,            intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell
  ! Local variables
  integer :: k

  do k = 1, this%n
    if (PCM_cell(k)) then
      this%ul(k) = this%u_mean(k)
      this%ur(k) = this%u_mean(k)
    endif
  enddo

end subroutine set_PCM_cells

!> Runs PPM_H4_2019 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_H4_2019), intent(inout) :: this    !< This reconstruction
  logical,       intent(in)    :: verbose !< True, if verbose
  integer,       intent(in)    :: stdout  !< I/O channel for stdout
  integer,       intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'PPM_H4_2019:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5), ull(5), urr(5) )

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,3.,5.,7.,9./) )
  call test%real_arr(5, this%u_mean, (/1.,3.,5.,7.,9./), 'Setting cell values')
  call test%real_arr(5, this%ul, (/1.,2.,4.,6.,9./), 'Left edge values', robits=2)
  call test%real_arr(5, this%ur, (/1.,4.,6.,8.,9./), 'Right edge values')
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
  call test%real_arr(5, ul, (/0.,2.,2.,2.,0./), 'dfdx on left edge', robits=3)
  call test%real_arr(5, um, (/0.,2.,2.,2.,0./), 'dfdx in center', robits=2)
  call test%real_arr(5, ur, (/0.,2.,2.,2.,0./), 'dfdx on right edge', robits=6)

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  call test%real_arr(5, um, (/1.,3.25,5.25,7.25,9./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_H4_2019:unit_tests testing with parabola'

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
  call test%real_arr(5, ul, (/1.,3.,12.,27.,61./), 'Return left edge', robits=6)
  call test%real_arr(5, ur, (/1.,12.,27.,48.,61./), 'Return right edge', robits=3)

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  unit_tests = test%summarize('PPM_H4_2019:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_c4_2019
!!

end module Recon1d_PPM_H4_2019
