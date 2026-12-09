! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Monotonized Piecewise Linear Method 1D reconstruction using polynomial representation
!!
!! This implementation of PLM follows White and Adcroft, 2008 \cite white2008.
!! The PLM slopes are first limited following Colella and Woodward, 1984, but are then
!! further limited to ensure the edge values moving across cell boundaries are monotone.
!! The first and last cells are always limited to PCM.
!!
!! This stores and evaluates the reconstruction using a polynomial representation which is
!! not preferred but was the form used in OM4.
module Recon1d_MPLM_WA_poly

use numerical_testing_type, only : testing
use Recon1d_MPLM_WA, only : MPLM_WA
use PLM_functions, only : PLM_reconstruction

implicit none ; private

public MPLM_WA_poly

!> Limited Monotonic PLM reconstruction following White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                 -> recon1d_mplm_wa   -> recon1d_plm_cw.dfdx()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_mplm_wa   -> recon1d_plm_cw.destroy()
!! - set_PCM_cells()           *locally defined
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (MPLM_WA) :: MPLM_WA_poly

  ! Legacy representation
  integer :: degree !< Degree of polynomial used in legacy representation
  real, allocatable, dimension(:,:) :: poly_coef !< Polynomial coefficients in legacy representation [A]

contains
  !> Implementation of the MPLM_WA_poly initialization
  procedure :: init => init
  !> Implementation of the MPLM_WA_poly reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the MPLM_WA_poly average over an interval [A]
  procedure :: average => average
  !> Implementation of the MPLM_WA_poly point value [A]
  procedure :: f => f
  !> Implementation of setting PCM in indicated cells of the MPLM_WA_poly reconstruction
  procedure :: set_PCM_cells => set_PCM_cells
  !> Implementation of unit tests for the MPLM_WA_poly reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type MPLM_WA_poly

contains

!> Initialize a 1D PLM reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(MPLM_WA_poly), intent(out) :: this      !< This reconstruction
  integer,             intent(in)  :: n         !< Number of cells in this column
  real, optional,      intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional,   intent(in)  :: check     !< If true, enable some consistency checking

  this%n = n

  allocate( this%u_mean(n) )
  allocate( this%ul(n) )
  allocate( this%ur(n) )

  this%h_neglect = tiny( this%u_mean(1) )
  if (present(h_neglect)) this%h_neglect = h_neglect
  this%check = .false.
  if (present(check)) this%check = check

  this%degree = 2
  allocate( this%poly_coef(n,2) )

  ! Not reflection symmetric because this scheme reproduces the OM4-era PLM
  this%claims_reflection = .false.

  this%is_initialized = .true.

  ! The polynomial representation passes this check, unlike MPLM_WA
  this%check_mean_of_edges = .true.

end subroutine init

!> Calculate a 1D MPLM_WA_poly reconstruction based on h(:) and u(:)
!!
!! This calls the same reconstruction routine as the OM4-era PLM scheme
!! (plm_functions::plm_reconstruction(), which is also used for regridding), so that the answers
!! are bitwise identical to REMAPPING_SCHEME="PLM" even with optimizations that do not preserve
!! the order of arithmetic.
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(MPLM_WA_poly), intent(inout) :: this !< This reconstruction
  real,           intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,           intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  integer :: k, n

  n = this%n

  call PLM_reconstruction( n, h(1:n), u(1:n), edge_values, this%poly_coef, this%h_neglect )

  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

!> Value of reconstruction at a point in cell k [A]
!!
!! This uses the same expressions as the point value in average(), and so as the OM4-era
!! function polynomial_functions::average_value_ppoly(), evaluating from the nearer edge so that
!! f(k,0.) and f(k,1.) are bitwise equal to the edge values ul(k) and ur(k).
real function f(this, k, x)
  class(MPLM_WA_poly), intent(in) :: this !< This reconstruction
  integer,            intent(in) :: k    !< Cell number
  real,               intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]

  xc = max( 0., min( 1., x ) )
  if (xc < 0.5) then
    f = this%ul(k) + xc * ( this%ur(k) - this%ul(k) )
  else
    f = this%ur(k) + ( 1. - xc ) * ( this%ul(k) - this%ur(k) )
  endif

end function f

!> Average between xa and xb for cell k of a 1D PLM reconstruction [A]
!! Note: this uses the simple polynomial form a + b * x  on x E (0,1)
!! which can overshoot at x=1
real function average(this, k, xa, xb)
  class(MPLM_WA_poly), intent(in) :: this !< This reconstruction
  integer,        intent(in) :: k    !< Cell number
  real,           intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,           intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]

  if (xb > xa) then
    average = this%poly_coef(k,1) &
            + this%poly_coef(k,2) * 0.5 * ( xb + xa )
  else ! Point value, using the same expressions as the OM4-era average_value_ppoly()
    if (xa < 0.5) then
      average = this%ul(k) + xa * ( this%ur(k) - this%ul(k) )
    else
      average = this%ur(k) + ( 1. - xa ) * ( this%ul(k) - this%ur(k) )
    endif
  endif

end function average

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(MPLM_WA_poly), intent(inout) :: this        !< This reconstruction
  logical,             intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell
  ! Local variables
  integer :: k

  call this%MPLM_WA%set_PCM_cells(PCM_cell)

  do k = 1, this%n
    if (PCM_cell(k)) then
      this%poly_coef(k,1) = this%u_mean(k)
      this%poly_coef(k,2) = 0.
    endif
  enddo

end subroutine set_PCM_cells

!> Runs PLM reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(MPLM_WA_poly), intent(inout) :: this    !< This reconstruction
  logical,             intent(in)    :: verbose !< True, if verbose
  integer,             intent(in)    :: stdout  !< I/O channel for stdout
  integer,             intent(in)    :: stderr  !< I/O channel for stderr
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
  call test%real_arr(3, ul, (/1.,2.,5./), 'Evaluation on left edge')
  call test%real_arr(3, um, (/1.,3.,5./), 'Evaluation in center')
  call test%real_arr(3, ur, (/1.,4.,5./), 'Evaluation on right edge')

  do k = 1, 3
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(3, ul, (/0.,2.,0./), 'dfdx on left edge')
  call test%real_arr(3, um, (/0.,2.,0./), 'dfdx in center')
  call test%real_arr(3, ur, (/0.,2.,0./), 'dfdx on right edge')

  do k = 1, 3
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.,3.25,5./), 'Return interval average')

  unit_tests = test%summarize('MPLM_WA_poly:unit_tests')

end function unit_tests

!> \namespace recon1d_mplm_wa_poly
!!

end module Recon1d_MPLM_WA_poly
