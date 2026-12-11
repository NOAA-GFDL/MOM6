! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction ported from "hybgen" module in Hycom, reproducing
!! the OM4-era evaluation of the reconstruction.
!!
!! This extends recon1d_plm_hybgen and differs in reconstruct(), which calls the OM4-era
!! mom_hybgen_remap::hybgen_plm_coefs(), and in average(), which uses the same expressions
!! as the OM4-era function polynomial_functions::average_value_ppoly(), so that the answers are bitwise
!! identical to REMAPPING_SCHEME="PLM_HYBGEN", including with optimizations that do not preserve
!! the order of arithmetic. The expressions of average(), the polynomial form for an interval and
!! the nearer edge for a vanishing interval (xa=xb), are not reflection symmetric, unlike those
!! of recon1d_plm_hybgen. f() uses the nearer-edge expressions, so that f(k,0.) and f(k,1.) are
!! bitwise equal to the edge values.
module Recon1d_PLM_hybgen_poly

use Recon1d_PLM_hybgen, only : PLM_hybgen
use MOM_hybgen_remap, only : hybgen_plm_coefs

implicit none ; private

public PLM_hybgen_poly

!> PLM reconstruction following "hybgen", reproducing the OM4-era evaluation.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                 -> recon1d_plm_hybgen.dfdx()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()           -> recon1d_plm_hybgen.unit_tests()
!! - destroy()                 *locally defined
!! - set_PCM_cells()           *locally defined
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_plm_hybgen.init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM_hybgen) :: PLM_hybgen_poly
  real, allocatable :: slp(:) !< Right minus left edge values, as used by the OM4-era average() [A]

contains
  !> Implementation of the PLM_hybgen_poly initialization
  procedure :: init => init
  !> Implementation of the PLM_hybgen_poly reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PLM_hybgen_poly average over an interval [A]
  procedure :: average => average
  !> Implementation of the PLM_hybgen_poly point value [A]
  procedure :: f => f
  !> Implementation of deallocation for PLM_hybgen_poly
  procedure :: destroy => destroy
  !> Implementation of the PLM_hybgen_poly replacement of cells with PCM
  procedure :: set_PCM_cells => set_PCM_cells

  !> Duplicate interface to reconstruct(), for extensions of this class
  procedure :: reconstruct_parent => reconstruct

end type PLM_hybgen_poly

contains

!> Initialize a 1D PLM_hybgen_poly reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PLM_hybgen_poly), intent(out) :: this      !< This reconstruction
  integer,                intent(in)  :: n         !< Number of cells in this column
  real, optional,         intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                   !! reconstructions [H]
  logical, optional,      intent(in)  :: check     !< If true, enable some consistency checking

  call this%PLM_hybgen%init( n, h_neglect=h_neglect, check=check )
  allocate( this%slp(n) )

  ! Not reflection symmetric because average() uses the OM4-era expressions of PLM_HYBGEN
  this%claims_reflection = .false.

end subroutine init

!> Calculate a 1D PLM reconstruction using the OM4-era hybgen_plm_coefs()
!!
!! The slopes and edge values are calculated with the same code as for
!! REMAPPING_SCHEME="PLM_HYBGEN" in mom_remapping::build_reconstructions_1d().
!! If the OM4-era code is retired, the routines called here should be moved rather than copied
!! or rewritten, keeping their module boundaries, because copies can compile differently.
subroutine reconstruct(this, h, u)
  class(PLM_hybgen_poly), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k, n

  n = this%n

  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

  call hybgen_plm_coefs(this%u_mean, h(1:n), this%slp, n, 1, this%h_neglect)

  do k = 1, n
    this%ul(k) = u(k) - 0.5 * this%slp(k) ! Left edge value of cell k
    this%ur(k) = u(k) + 0.5 * this%slp(k) ! Right edge value of cell k
  enddo

end subroutine reconstruct

!> Value of reconstruction at a point in cell k [A]
!!
!! This uses the same expressions as the point value in average(), and so as the OM4-era
!! function polynomial_functions::average_value_ppoly(), evaluating from the nearer edge so that
!! f(k,0.) and f(k,1.) are bitwise equal to the edge values ul(k) and ur(k).
real function f(this, k, x)
  class(PLM_hybgen_poly), intent(in) :: this !< This reconstruction
  integer,               intent(in) :: k    !< Cell number
  real,                  intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]

  xc = max( 0., min( 1., x ) )
  if (xc < 0.5) then
    f = this%ul(k) + xc * ( this%ur(k) - this%ul(k) )
  else
    f = this%ur(k) + ( 1. - xc ) * ( this%ul(k) - this%ur(k) )
  endif

end function f

!> Average between xa and xb for cell k of a 1D PLM reconstruction [A]
!!
!! For xb>xa this integrates the polynomial form of the reconstruction. For xa=xb the point value
!! is evaluated from the nearer edge. Both are as in polynomial_functions::average_value_ppoly().
real function average(this, k, xa, xb)
  class(PLM_hybgen_poly), intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,          intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: xmab ! Mid-point between xa and xb (0 to 1) [nondim]

  if (xb > xa) then
    xmab = 0.5 * ( xa + xb )
    average = this%ul(k) + xmab * this%slp(k)
  else ! Point value, using the same expressions as the OM4-era average_value_ppoly()
    if (xa < 0.5) then
      average = this%ul(k) + xa * ( this%ur(k) - this%ul(k) )
    else
      average = this%ur(k) + ( 1. - xa ) * ( this%ul(k) - this%ur(k) )
    endif
  endif

end function average

!> Deallocate the PLM_hybgen_poly reconstruction
subroutine destroy(this)
  class(PLM_hybgen_poly), intent(inout) :: this !< This reconstruction

  call this%PLM_hybgen%destroy()
  deallocate( this%slp )

end subroutine destroy

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(PLM_hybgen_poly), intent(inout) :: this        !< This reconstruction
  logical,                intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell
  ! Local variables
  integer :: k

  call this%PLM_hybgen%set_PCM_cells(PCM_cell)
  do k = 1, this%n
    if (PCM_cell(k)) this%slp(k) = 0.
  enddo

end subroutine set_PCM_cells

!> \namespace recon1d_plm_hybgen_poly
!!
!! \section section_recon1d_plm_hybgen_poly PLM (hybgen) reproducing OM4-era answers
!!
!! This is recon1d_plm_hybgen with the slopes calculated by hybgen_plm_coefs() and the evaluation
!! of averages changed to reproduce the OM4-era scheme REMAPPING_SCHEME="PLM_HYBGEN" bitwise. Use
!! recon1d_plm_hybgen for new work.

end module Recon1d_PLM_hybgen_poly
