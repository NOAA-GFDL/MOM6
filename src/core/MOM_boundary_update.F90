! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Controls where open boundary conditions are applied
module MOM_boundary_update

use MOM_cpu_clock,             only : cpu_clock_id, cpu_clock_begin, cpu_clock_end, CLOCK_ROUTINE
use MOM_diag_mediator,         only : time_type
use MOM_error_handler,         only : MOM_mesg, MOM_error, FATAL, WARNING
use MOM_error_handler,         only : callTree_enter, callTree_leave
use MOM_file_parser,           only : get_param, log_version, param_file_type, log_param
use MOM_grid,                  only : ocean_grid_type
use MOM_dyn_horgrid,           only : dyn_horgrid_type
use MOM_open_boundary,         only : ocean_obc_type, chksum_OBC_segments
use MOM_open_boundary,         only : read_OBC_dynamics_data, read_OBC_tracer_data
use MOM_open_boundary,         only : update_OBC_dynamics_data, update_OBC_tracer_data
use MOM_string_functions,      only : lowercase
use MOM_unit_scaling,          only : unit_scale_type
use MOM_tracer_registry,       only : tracer_registry_type
use MOM_variables,             only : thermo_var_ptrs
use MOM_verticalGrid,          only : verticalGrid_type
use DOME_initialization,       only : DOME_OBC_CS, DOME_OBC_init, DOME_set_OBC_data
use DOME_initialization,       only : DOME_OBC_end
use tidal_bay_initialization,  only : tidal_bay_OBC_CS, tidal_bay_OBC_init, tidal_bay_set_OBC_data
use tidal_bay_initialization,  only : tidal_bay_OBC_end
use Kelvin_initialization,     only : Kelvin_OBC_CS, Kelvin_OBC_init, Kelvin_set_OBC_data
use Kelvin_initialization,     only : Kelvin_OBC_end
use shelfwave_initialization,  only : shelfwave_OBC_CS, shelfwave_OBC_init, shelfwave_set_OBC_data
use shelfwave_initialization,  only : shelfwave_OBC_end
use dyed_channel_initialization, only : dyed_channel_OBC_CS, dyed_channel_OBC_init
use dyed_channel_initialization, only : dyed_channel_set_OBC_tracer_data, dyed_channel_update_flow
use dyed_channel_initialization, only : dyed_channel_OBC_end
use dyed_obcs_initialization,  only : dyed_obcs_set_OBC_data
use supercritical_initialization, only : supercritical_OBC_CS, supercritical_OBC_init
use supercritical_initialization, only : supercritical_set_OBC_data, supercritical_OBC_end
use user_initialization,       only : user_set_OBC_data

implicit none ; private

#include <MOM_memory.h>

public OBC_case_init, initialize_user_OBCs, update_OBC_data, OBC_case_end

!> The control structure for the MOM_boundary_update module
type, public :: update_OBC_CS ; private
  character(len=200) :: case_config = "none" !< The value of OBC_USER_CONFIG in lowercase
  logical :: debug_OBCs = .false.       !< If true, write verbose OBC values for debugging purposes.
  logical :: value_update_bug = .true.  !< If true, recover a bug that OBC segment data does not
                                        !! update if all segments use 'value' and none uses 'file'.
  integer :: nk_OBC_debug = 0           !< The number of layers of OBC segment data to write out
                                        !! in full when DEBUG_OBCS is true.
  !>@{ Control structures for named OBC specifications
  type(DOME_OBC_CS)          :: DOME_OBC
  type(Kelvin_OBC_CS)        :: Kelvin_OBC
  type(tidal_bay_OBC_CS)     :: tidal_bay_OBC
  type(shelfwave_OBC_CS)     :: shelfwave_OBC
  type(dyed_channel_OBC_CS)  :: dyed_channel_OBC
  type(supercritical_OBC_CS) :: supercritical_OBC
  !>@}
end type update_OBC_CS

integer :: id_clock_pass !< A CPU time clock ID

! character(len=40)  :: mdl = "MOM_boundary_update" ! This module's name.

contains

!> Read the parameters for updating open boundary data, and set up the open boundary case that
!! is selected by OBC_USER_CONFIG.
subroutine OBC_case_init(G, GV, US, param_file, CS, OBC, tr_Reg)
  type(ocean_grid_type),      intent(in) :: G    !< Ocean grid structure
  type(verticalGrid_type),    intent(in) :: GV   !< Ocean vertical grid structure
  type(unit_scale_type),      intent(in) :: US   !< A dimensional unit scaling type
  type(param_file_type),      intent(in) :: param_file !< Parameter file to parse
  type(update_OBC_CS),        pointer    :: CS         !< Control structure for OBCs
  type(ocean_OBC_type),       pointer    :: OBC        !< Open boundary structure
  type(tracer_registry_type), pointer    :: tr_Reg     !< Tracer registry.

  ! Local variables
  logical :: debug
  logical :: enable_bugs  ! If true, the defaults for recently added bug-fix flags are set to
                          ! recreate the bugs, or if false bugs are only used if actively selected.
  character(len=40)  :: mdl = "MOM_boundary_update" ! This module's name.
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  if (associated(CS)) then
    call MOM_error(WARNING, "OBC_case_init called with an associated "// &
                            "control structure.")
    return
  else ; allocate(CS) ; endif

  call log_version(param_file, mdl, version, "")

  call get_param(param_file, mdl, "ENABLE_BUGS_BY_DEFAULT", enable_bugs, &
                 default=.true., do_not_log=.true.)  ! This is logged from MOM.F90.
  call get_param(param_file, mdl, "OBC_VALUE_UPDATE_BUG", CS%value_update_bug, &
                 "If true, recover a bug that OBC segment data does not update if all segments "//&
                 "use 'value' and none uses 'file'.", default=enable_bugs)
  call get_param(param_file, mdl, "OBC_USER_CONFIG", CS%case_config, default="none", &
                 do_not_log=.true.)  ! This is logged from open_boundary_config.
  CS%case_config = lowercase(CS%case_config)
  call get_param(param_file, mdl, "DEBUG", debug, &
                 "If true, write out verbose debugging data.", &
                 default=.false., debuggingParam=.true.)
  call get_param(param_file, mdl, "DEBUG_OBCS", CS%debug_OBCs, &
                 "If true, write out verbose debugging data about OBCs.", &
                 default=.false., debuggingParam=.true.)
  call get_param(param_file, mdl, "NK_OBC_DEBUG", CS%nk_OBC_debug, &
                 "The number of layers of OBC segment data to write out in full "//&
                 "when DEBUG_OBCS is true.", &
                 default=0, debuggingParam=.true., do_not_log=.not.CS%debug_OBCs)

  ! Set up the selected case, and set whether its data vary in time.  For "none" and "dyed_obcs",
  ! OBC%update_OBC is set in initialize_segment_data.
  select case (trim(CS%case_config))
    case ("dome")
      call DOME_OBC_init(param_file, CS%DOME_OBC, G, GV, US, OBC, tr_Reg)
      OBC%update_OBC = .false.
    case ("supercritical")
      call supercritical_OBC_init(param_file, CS%supercritical_OBC, US)
      OBC%update_OBC = .false.
    case ("user")
      OBC%update_OBC = .false.
    case ("dyed_channel")
      call dyed_channel_OBC_init(param_file, CS%dyed_channel_OBC, US)
      OBC%update_OBC = .true.
    case ("kelvin")
      call Kelvin_OBC_init(param_file, CS%Kelvin_OBC, US)
      OBC%update_OBC = .true.
    case ("shelfwave")
      call shelfwave_OBC_init(param_file, CS%shelfwave_OBC, G, US)
      OBC%update_OBC = .true.
    case ("tidal_bay")
      call tidal_bay_OBC_init(param_file, CS%tidal_bay_OBC, US)
      OBC%update_OBC = .true.
  end select

end subroutine OBC_case_init

!> Set the initial open boundary data of the configuration selected by OBC_USER_CONFIG.
subroutine initialize_user_OBCs(tv, OBC, CS, G, GV, US, PF, tracer_Reg)
  type(ocean_grid_type),      intent(inout) :: G    !< The ocean's grid structure.
  type(verticalGrid_type),    intent(in)    :: GV   !< The ocean's vertical grid structure.
  type(unit_scale_type),      intent(in)    :: US   !< A dimensional unit scaling type
  type(thermo_var_ptrs),      intent(inout) :: tv   !< A structure pointing to various thermodynamic
                                                    !! variables
  type(ocean_OBC_type),       pointer       :: OBC   !< The open boundary condition control structure.
  type(update_OBC_CS),        pointer       :: CS   !< Control structure for OBCs
  type(param_file_type),      intent(in)    :: PF   !< A structure indicating the open file to parse
                                                    !! for model parameter values.
  type(tracer_registry_type), pointer       :: tracer_Reg !< A pointer to the tracer registry

  ! Local variables
  character(len=200) :: config
  character(len=40)  :: mdl = "MOM_boundary_update" ! This module's name.

  if (.not. associated(OBC)) return

  call callTree_enter('initialize_user_OBCs()')

  ! This controls user code for setting open boundary data
  call get_param(PF, mdl, "OBC_USER_CONFIG", config, default="none", do_not_log=.true.)
  config = lowercase(config)
  if (trim(config) == "dome") then
    call DOME_set_OBC_data(OBC, CS%DOME_OBC, tv, G, GV, US)
  elseif (trim(config) == "dyed_channel") then
    call dyed_channel_set_OBC_tracer_data(OBC, G, GV, PF, tracer_Reg)
  elseif (trim(config) == "dyed_obcs") then
    call dyed_obcs_set_OBC_data(OBC, G, GV, PF, tracer_Reg)
  elseif (lowercase(trim(config)) == "supercritical") then
    call supercritical_set_OBC_data(OBC, CS%supercritical_OBC, G, GV)
  elseif (trim(config) == "user") then
    call user_set_OBC_data(OBC, tv, G, GV, PF, tracer_Reg)
  endif

  call callTree_leave('initialize_user_OBCs()')

end subroutine initialize_user_OBCs

!> Calls appropriate routine to update the open boundary conditions.
subroutine update_OBC_data(OBC, G, GV, US, tv, h, CS, Time)
  type(ocean_grid_type),                     intent(in)    :: G    !< Ocean grid structure
  type(verticalGrid_type),                   intent(in)    :: GV   !< Ocean vertical grid structure
  type(unit_scale_type),                     intent(in)    :: US   !< A dimensional unit scaling type
  type(thermo_var_ptrs),                     intent(in)    :: tv   !< Thermodynamics structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(inout) :: h    !< layer thicknesses [H ~> m or kg m-2]
  type(ocean_OBC_type),                      pointer       :: OBC  !< Open boundary structure
  type(update_OBC_CS),                       pointer       :: CS   !< Control structure for OBCs
  type(time_type),                           intent(in)    :: Time !< Model time

  select case (trim(CS%case_config))
    case ("dyed_channel")
      call dyed_channel_update_flow(OBC, CS%dyed_channel_OBC, G, GV, US, h, Time)
    case ("kelvin")
      call Kelvin_set_OBC_data(OBC, CS%Kelvin_OBC, G, GV, US, h, Time)
    case ("shelfwave")
      call shelfwave_set_OBC_data(OBC, CS%shelfwave_OBC, G, GV, US, h, Time)
    case ("tidal_bay")
      call tidal_bay_set_OBC_data(OBC, CS%tidal_bay_OBC, G, GV, US, h, Time)
  end select

  if (.not. OBC%user_BCs_set_globally) then
    ! Update dynamics
    if (OBC%any_needs_IO_for_data) &
      call read_OBC_dynamics_data(G, GV, US, OBC, tv, h, Time)
    if ((.not. CS%value_update_bug) .or. &
        (OBC%any_needs_IO_for_data .or. OBC%add_tide_constituents)) &
      call update_OBC_dynamics_data(G, GV, US, OBC, h, Time)
    ! Update tracers: this is the old incorrect path. See step_MOM_tracer_dyn for the locked path.
    ! If DT_OBC_SEG_UPDATE_OBGC is used (not recommended), BGC has its own update schedule, which
    ! may happen in between tracer steps.
    if ((.not. OBC%ignore_dt_obc_bgc) .and. OBC%any_needs_IO_for_data .and. OBC%tracer_dz_bug) then
      call read_OBC_tracer_data(G, GV, US, OBC, Time, include_bgc=OBC%update_OBC_seg_data)
      call update_OBC_tracer_data(OBC, include_bgc=OBC%update_OBC_seg_data)
    endif
  endif

  if (CS%debug_OBCs) call chksum_OBC_segments(OBC, G, GV, US, CS%nk_OBC_debug)

end subroutine update_OBC_data

!> Clean up the open boundary case and deallocate the control structure of this module.
subroutine OBC_case_end(CS)
  type(update_OBC_CS), pointer :: CS !< Control structure for OBCs

  select case (trim(CS%case_config))
    case ("dome")
      call DOME_OBC_end(CS%DOME_OBC)
    case ("supercritical")
      call supercritical_OBC_end(CS%supercritical_OBC)
    case ("dyed_channel")
      call dyed_channel_OBC_end(CS%dyed_channel_OBC)
    case ("kelvin")
      call Kelvin_OBC_end(CS%Kelvin_OBC)
    case ("shelfwave")
      call shelfwave_OBC_end(CS%shelfwave_OBC)
    case ("tidal_bay")
      call tidal_bay_OBC_end(CS%tidal_bay_OBC)
  end select

  deallocate(CS)
end subroutine OBC_case_end

!> \namespace mom_boundary_update
!! This module updates the open boundary arrays when time-varying.
!! It caused a circular dependency with the tidal_bay and other setups when in
!! MOM_open_boundary.
!!
!! A small fragment of the grid is shown below:
!!
!!    j+1  x ^ x ^ x   At x:  q, CoriolisBu
!!    j+1  > o > o >   At ^:  v, tauy
!!    j    x ^ x ^ x   At >:  u, taux
!!    j    > o > o >   At o:  h, bathyT, buoy, tr, T, S, Rml, ustar
!!    j-1  x ^ x ^ x
!!        i-1  i  i+1  At x & ^:
!!           i  i+1    At > & o:
!!
!! The boundaries always run through q grid points (x).

end module MOM_boundary_update
