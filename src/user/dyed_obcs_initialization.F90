! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Dyed open boundary conditions; OBC_USER_CONFIG="dyed_obcs" or "dyed_channel"
module dyed_obcs_initialization

use MOM_error_handler,   only : MOM_error, WARNING
use MOM_file_parser,     only : get_param, param_file_type
use MOM_open_boundary,   only : ocean_OBC_type, register_segment_tracer
use MOM_tracer_registry, only : tracer_registry_type, tracer_name_lookup
use MOM_tracer_registry, only : tracer_type
use MOM_verticalGrid,    only : verticalGrid_type

implicit none ; private

#include <MOM_memory.h>

public dyed_obcs_OBC_init

contains

!> Register the dye tracers on the open boundary segments with their constant inflow values.
subroutine dyed_obcs_OBC_init(param_file, GV, OBC, tr_Reg)
  type(param_file_type),      intent(in) :: param_file !< parameter file.
  type(verticalGrid_type),    intent(in) :: GV         !< The ocean's vertical grid structure.
  type(ocean_OBC_type),       pointer    :: OBC        !< OBC registry.
  type(tracer_registry_type), pointer    :: tr_Reg     !< Tracer registry.

  ! Local variables
  character(len=40)  :: mdl = "dyed_obcs_OBC_init" ! This subroutine's name.
  character(len=80)  :: name
  integer :: m, n, ntr_id
  integer :: n_dye ! Number of regional dye tracers
  real :: dye      ! Inflow dye concentration [arbitrary]
  real :: dye_obc_inflow  ! Inflow value of obc dye concentration [arbitrary]
  integer :: ntr   ! Number of dye tracers
  type(tracer_type), pointer      :: tr_ptr => NULL()

  if (.not.associated(OBC)) return

  call get_param(param_file, mdl, "NUM_DYED_TRACERS", ntr, &
                 "The number of dyed_obc tracers in this run. Each tracer "//&
                 "should have a separate boundary segment.  "//&
                 "If not present, use NUM_DYE_TRACERS.", default=-1, do_not_log=.true.)
  if (ntr == -1) then
    !for backward compatibility
    call get_param(param_file, mdl, "NUM_DYE_TRACERS", ntr, &
                   "The number of dye tracers in this run. Each tracer "//&
                   "should have a separate boundary segment.", default=0, do_not_log=.true.)
    n_dye = 0
  else
    call get_param(param_file, mdl, "NUM_DYE_TRACERS", n_dye, &
                   "The number of dye tracers in this run. Each tracer "//&
                   "should have a separate region.", default=0, do_not_log=.true.)
  endif

  call get_param(param_file, mdl, "DYE_OBC_INFLOW", dye_obc_inflow, &
                 "The OBC inflow value of dye tracers.", units="kg kg-1", &
                 default=1.0)

  if (OBC%number_of_segments < ntr) then
    call MOM_error(WARNING, "Error in dyed_obc segment setup")
    return   !!! Need a better error message here
  endif

  ! Set the inflow values of the dyes, one per segment.
  ! We know the order: north, south, east, west
  do m=1,ntr
    write(name,'("dye_",I2.2)') m+n_dye  !after regional dye tracers
    call tracer_name_lookup(tr_Reg, ntr_id, tr_ptr, name)

    do n=1,OBC%number_of_segments
      if (n == m) then
        dye = dye_obc_inflow
      else
        dye = 0.0
      endif
      call register_segment_tracer(tr_ptr, ntr_id, param_file, GV, &
                                   OBC%segment(n), OBC_scalar=dye)
    enddo
  enddo

end subroutine dyed_obcs_OBC_init

!> \namespace dyed_obcs_initialization
!!
!! Setting dyes, one for painting the inflow on each side.
end module dyed_obcs_initialization
