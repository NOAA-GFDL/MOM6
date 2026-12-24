! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The "super critical" configuration
module supercritical_initialization

use MOM_error_handler, only : MOM_error, FATAL
use MOM_file_parser,   only : get_param, param_file_type
use MOM_grid,          only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type, rotate_OBC_segment_direction
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W
use MOM_unit_scaling,  only : unit_scale_type
use MOM_verticalGrid,  only : verticalGrid_type

implicit none ; private

#include <MOM_memory.h>

public supercritical_OBC_init, supercritical_set_OBC_data, supercritical_OBC_end

!> Control structure for supercritical open boundaries.
type, public :: supercritical_OBC_CS ; private
  real :: zonal_flow !< Inflow speed [L T-1 ~> m s-1]
end type supercritical_OBC_CS

contains

!> Read the parameters of the supercritical open boundaries.
subroutine supercritical_OBC_init(param_file, CS, US)
  type(param_file_type),      intent(in)    :: param_file !< parameter file.
  type(supercritical_OBC_CS), intent(inout) :: CS         !< Supercritical control structure.
  type(unit_scale_type),      intent(in)    :: US         !< A dimensional unit scaling type

  ! Local variables
  character(len=40)  :: mdl = "supercritical_OBC_init" ! This subroutine's name.

  call get_param(param_file, mdl, "SUPERCRITICAL_ZONAL_FLOW", CS%zonal_flow, &
                 "Constant zonal flow imposed at upstream open boundary.", &
                 units="m/s", default=8.57, scale=US%m_s_to_L_T)

end subroutine supercritical_OBC_init

!> Clean up the supercritical open boundary control structure.
subroutine supercritical_OBC_end(CS)
  type(supercritical_OBC_CS), intent(inout) :: CS !< Supercritical control structure.

  ! There is nothing to deallocate in this control structure.

end subroutine supercritical_OBC_end

!> This subroutine sets the properties of flow at open boundary conditions.
subroutine supercritical_set_OBC_data(OBC, CS, G, GV)
  type(ocean_OBC_type),       pointer    :: OBC !< This open boundary condition type specifies
                                                !! whether, where, and what open boundary
                                                !! conditions are used.
  type(supercritical_OBC_CS), intent(in) :: CS  !< Supercritical control structure.
  type(ocean_grid_type),      intent(in) :: G   !< The ocean's grid structure.
  type(verticalGrid_type),    intent(in) :: GV  !< The ocean's vertical grid structure
  ! Local variables
  integer :: unrot_dir ! The unrotated direction of the segment
  integer :: turns    ! Number of index quarter turns
  integer :: i, j, k, l
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB
  type(OBC_segment_type), pointer :: segment => NULL() ! pointer to segment type list

  if (.not.associated(OBC)) call MOM_error(FATAL, 'supercritical_initialization.F90: '// &
        'supercritical_set_OBC_data() was called but OBC type was not initialized!')

  turns = modulo(G%HI%turns, 4)

  do l=1, OBC%number_of_segments
    segment => OBC%segment(l)
    if (.not. segment%on_pe) cycle
    if (segment%gradient) cycle
    if (segment%oblique .and. .not. segment%nudged .and. .not. segment%Flather) cycle

    unrot_dir = segment%direction
    if (turns /= 0) unrot_dir = rotate_OBC_segment_direction(segment%direction, -turns)

    if ((unrot_dir == OBC_DIRECTION_E) .or. (unrot_dir == OBC_DIRECTION_W)) then
      jsd = segment%HI%jsd ; jed = segment%HI%jed
      IsdB = segment%HI%IsdB ; IedB = segment%HI%IedB
      do k=1,GV%ke
        do j=jsd,jed ; do I=IsdB,IedB
          if (segment%specified .or. segment%nudged) then
            segment%normal_vel(I,j,k) = CS%zonal_flow
          endif
          if (segment%specified) then
            segment%normal_trans(I,j,k) = CS%zonal_flow * G%dyCu(I,j)
          endif
        enddo ; enddo
      enddo
      do j=jsd,jed ; do I=IsdB,IedB
        segment%normal_vel_bt(I,j) = CS%zonal_flow
      enddo ; enddo
    else
      isd = segment%HI%isd ; ied = segment%HI%ied
      JsdB = segment%HI%JsdB ; JedB = segment%HI%JedB
      do J=JsdB,JedB ; do i=isd,ied
        segment%normal_vel_bt(i,J) = 0.0
      enddo ; enddo
    endif
  enddo

end subroutine supercritical_set_OBC_data

!> \namespace supercritical_initialization
!!
!! The module configures the model for the "supercritical" experiment.
!! https://marine.rutgers.edu/po/index.php?model=test-problems&title=supercritical
end module supercritical_initialization
