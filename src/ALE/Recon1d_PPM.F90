! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The parent class for the piecewise parabolic 1D reconstructions
!!
!! This holds the edge values and the consistency checks that are common to all the piecewise
!! parabolic reconstructions. The checks that a particular reconstruction does not pass are
!! switched off by setting the corresponding check_* flag to false in its init().
module Recon1d_PPM

use Recon1d_type, only : Recon1d

implicit none ; private

public PPM

!> The parent class for the piecewise parabolic reconstructions, which are described by the cell
!! means and the values at the left and right edges of each cell
!!
!! The check_* flags select which of the checks in check_reconstruction() are applied. They
!! default to true and are set to false, in its init(), by a reconstruction that is known not
!! to pass the check.
type, abstract, extends (Recon1d) :: PPM

  real, allocatable :: ul(:) !< Left edge value [A]
  real, allocatable :: ur(:) !< Right edge value [A]

  logical :: check_edges_bounded = .true. !< True if each edge value is bounded by the means of
                                          !! the two cells sharing the edge
  logical :: check_edges_ordered = .true. !< True if the cell mean, the edge value and the
                                          !! neighboring edge value, are ordered at each edge,
                                          !! i.e. the reconstruction is monotonic across the edge
  logical :: check_end_cells = .true. !< True if the first and last cells, and the edges they
                                      !! share with their neighbors, are checked. This is false
                                      !! for reconstructions with round-off level inconsistencies
                                      !! in the first and last cells, e.g. from extrapolation.

contains
  !> Checks the edge values for consistency with the cell means, as selected by the check_* flags
  procedure :: check_reconstruction => check_reconstruction

end type PPM

contains

!> Checks the PPM reconstruction for consistency and returns True if a check fails, False otherwise
!!
!! The cell means must equal u. Each cell must be monotonic, i.e. have no interior extremum.
!! The other checks are applied as selected by the check_* flags.
logical function check_reconstruction(this, h, u)
  class(PPM), intent(in) :: this !< This reconstruction
  real,       intent(in) :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in) :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k, k1, kn

  check_reconstruction = .false.

  ! Simply checks the internal copy of "u" is exactly equal to "u"
  do k = 1, this%n
    if ( abs( this%u_mean(k) - u(k) ) > 0. ) check_reconstruction = .true.
  enddo

  ! The range of cells checked, k1 to kn, and of the edges between them
  k1 = 1 ; kn = this%n
  if (.not. this%check_end_cells) then
    k1 = 2 ; kn = this%n - 1
  endif

  ! If (u - ul) has the opposite sign from (ur - u), then this cell has an interior extremum
  do k = k1, kn
    if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ur(k) - this%u_mean(k) ) < 0. ) check_reconstruction = .true.
  enddo

  if (this%check_edges_bounded) then
    ! Check bounding of right edges, w.r.t. the cell means
    do K = k1, kn-1
      if ( ( this%ur(k) - this%u_mean(k) ) * ( this%u_mean(k+1) - this%ur(k) ) < 0. ) check_reconstruction = .true.
    enddo

    ! Check bounding of left edges, w.r.t. the cell means
    do K = k1+1, kn
      if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ul(k) - this%u_mean(k-1) ) < 0. ) check_reconstruction = .true.
    enddo
  endif

  if (this%check_edges_ordered) then
    ! Check bounding of right edges, w.r.t. this cell mean and the next cell left edge
    do K = k1, kn-1
      if ( ( this%ur(k) - this%u_mean(k) ) * ( this%ul(k+1) - this%ur(k) ) < 0. ) check_reconstruction = .true.
    enddo

    ! Check bounding of left edges, w.r.t. this cell mean and the previous cell right edge
    do K = k1+1, kn
      if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ul(k) - this%ur(k-1) ) < 0. ) check_reconstruction = .true.
    enddo
  endif

end function check_reconstruction

end module Recon1d_PPM
