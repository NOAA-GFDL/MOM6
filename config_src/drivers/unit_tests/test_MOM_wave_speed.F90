! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

program test_MOM_wave_speed

use MOM_wave_speed, only : wave_speed_unit_tests
use MOM_error_handler, only : set_skip_mpi

implicit none

call set_skip_mpi(.true.) ! This unit test is not expecting MPI to be used

if ( wave_speed_unit_tests(.true.) ) stop 1

end program test_MOM_wave_speed
