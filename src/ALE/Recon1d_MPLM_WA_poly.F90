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
!! - remap_to_sub_grid()       *locally defined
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

#undef USE_BASE_CLASS_REMAP
#ifndef USE_BASE_CLASS_REMAP
! This block is here to test whether the compiler can do better if we have local copies of
! the remapping functions.
  !> Remaps the column to subgrid h_sub
  procedure :: remap_to_sub_grid => remap_to_sub_grid
#endif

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

#ifndef USE_BASE_CLASS_REMAP
! This block is needed to enable the "bounded"  to test whether the compiler can do better if we have local copies of
! the remapping functions.

!> Remaps the column to subgrid h_sub
!!
!! It is assumed that h_sub is a perfect sub-grid of h0, meaning each h0 cell
!! can be constructed by joining a contiguous set of h_sub cells. The integer
!! indices isrc_start, isrc_end, isub_src provide this mapping, and are
!! calculated in MOM_remapping
subroutine remap_to_sub_grid(this, h0, u0, n1, h_sub, &
                                   isrc_start, isrc_end, isrc_max, isub_src, &
                                   u_sub, uh_sub, u02_err)
  class(MPLM_WA_poly), intent(in) :: this !< 1-D reconstruction type
  real,    intent(in)  :: h0(*)  !< Source grid widths (size n0) [H]
  real,    intent(in)  :: u0(*)  !< Source grid widths (size n0) [H]
  integer, intent(in)  :: n1      !< Number of cells in target grid
  real,    intent(in)  :: h_sub(*) !< Overlapping sub-cell thicknesses, h_sub [H]
  integer, intent(in)  :: isrc_start(*) !< Index of first sub-cell within each source cell
  integer, intent(in)  :: isrc_end(*) !< Index of last sub-cell within each source cell
  integer, intent(in)  :: isrc_max(*) !< Index of thickest sub-cell within each source cell
  integer, intent(in)  :: isub_src(*) !< Index of source cell for each sub-cell
  real,    intent(out) :: u_sub(*) !< Sub-cell cell averages (size n1) [A]
  real,    intent(out) :: uh_sub(*) !< Sub-cell cell integrals (size n1) [A H]
  real,    intent(out) :: u02_err !< Integrated reconstruction error estimates [A H]
  ! Local variables
  integer :: i_sub ! Index of sub-cell
  integer :: i0 ! Index into h0(1:n0), source column
  integer :: i_max ! Used to record which sub-cell is the largest contribution of a source cell
  real :: dh_max ! Used to record which sub-cell is the largest contribution of a source cell [H]
  real :: xa, xb ! Non-dimensional position within a source cell (0..1) [nondim]
  real :: dh ! The width of the sub-cell [H]
  real :: duh ! The total amount of accumulated stuff (u*h) [A H]
  real :: dh0_eff ! Running sum of source cell thickness [H]
  integer :: i0_last_thick_cell, n0
  real :: u0_min(this%n), u0_max(this%n) ! Min/max of u0 for each source cell [A]
  real :: ul, ur ! left/right edge values of cell i0 [A]

  n0 = this%n

  i0_last_thick_cell = 0
  do i0 = 1, n0
    ul = this%ul(i0)
    ur = this%ur(i0)
    u0_min(i0) = min(ul, ur)
    u0_max(i0) = max(ul, ur)
    if (h0(i0)>0.) i0_last_thick_cell = i0
  enddo

  ! Loop over each sub-cell to calculate average/integral values within each sub-cell.
  ! Uses: h_sub, isub_src, h0_eff
  ! Sets: u_sub, uh_sub
  xa = 0.
  dh0_eff = 0.
  u02_err = 0.
  do i_sub = 1, n0+n1

    ! Sub-cell thickness from loop above
    dh = h_sub(i_sub)

    ! Source cell
    i0 = isub_src(i_sub)

    ! Evaluate average and integral for sub-cell i_sub.
    ! Integral is over distance dh but expressed in terms of non-dimensional
    ! positions with source cell from xa to xb  (0 <= xa <= xb <= 1).
    dh0_eff = dh0_eff + dh ! Cumulative thickness within the source cell
    if (h0(i0)>0.) then
      xb = dh0_eff / h0(i0) ! This expression yields xa <= xb <= 1.0
      xb = min(1., xb) ! This is only needed when the total target column is wider than the source column
      u_sub(i_sub) = this%average( i0, xa, xb )
    else ! Vanished cell
      xb = 1.
      u_sub(i_sub) = u0(i0)
    endif
    uh_sub(i_sub) = dh * u_sub(i_sub)
    u_sub(i_sub) = max( u_sub(i_sub), u0_min(i0) )
    u_sub(i_sub) = min( u_sub(i_sub), u0_max(i0) )

    if (isub_src(i_sub+1) /= i0) then
      ! If the next sub-cell is in a different source cell, reset the position counters
      dh0_eff = 0.
      xa = 0.
    else
      xa = xb ! Next integral will start at end of last
    endif

  enddo
  i_sub = n0+n1+1
  ! Sub-cell thickness from loop above
  dh = h_sub(i_sub)
  ! Source cell
  i0 = isub_src(i_sub)

  ! Evaluate average and integral for sub-cell i_sub.
  ! Integral is over distance dh but expressed in terms of non-dimensional
  ! positions with source cell from xa to xb  (0 <= xa <= xb <= 1).
  dh0_eff = dh0_eff + dh ! Cumulative thickness within the source cell
  if (h0(i0)>0.) then
    xb = dh0_eff / h0(i0) ! This expression yields xa <= xb <= 1.0
    xb = min(1., xb) ! This is only needed when the total target column is wider than the source column
    u_sub(i_sub) = this%average( i0, xa, xb )
  else ! Vanished cell
    xb = 1.
    u_sub(i_sub) = u0(i0)
  endif
  u_sub(i_sub) = max( u_sub(i_sub), u0_min(i0) )
  u_sub(i_sub) = min( u_sub(i_sub), u0_max(i0) )
  uh_sub(i_sub) = dh * u_sub(i_sub)

  ! Loop over each source cell substituting the integral/average for the thickest sub-cell (within
  ! the source cell) with the residual of the source cell integral minus the other sub-cell integrals
  ! aka a genius algorithm for accurate conservation when remapping from Robert Hallberg (\@Hallberg-NOAA).
  ! Uses: i0_last_thick_cell, isrc_max, h_sub, isrc_start, isrc_end, uh_sub, u0, h0
  ! Updates: uh_sub
  do i0 = 1, i0_last_thick_cell
    i_max = isrc_max(i0)
    dh_max = h_sub(i_max)
    if (dh_max > 0.) then
      ! duh will be the sum of sub-cell integrals within the source cell except for the thickest sub-cell.
      duh = 0.
      do i_sub = isrc_start(i0), isrc_end(i0)
        if (i_sub /= i_max) duh = duh + uh_sub(i_sub)
      enddo
      uh_sub(i_max) = u0(i0)*h0(i0) - duh
      u02_err = u02_err + max( abs(uh_sub(i_max)), abs(u0(i0)*h0(i0)), abs(duh) )
    endif
  enddo

  ! This should not generally be used
  if (this%check) then
    if ( this%check_reconstruction(h0, u0) ) stop 912 ! A debugger is required to understand why this failed
  endif

end subroutine remap_to_sub_grid
#endif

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
