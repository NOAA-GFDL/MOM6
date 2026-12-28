! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

program test_MOM_tracer_near_empty
use MOM_tracer_advect, only : tracer_advect_unit_tests
implicit none

if (tracer_advect_unit_tests()) stop 1
end program test_MOM_tracer_near_empty
