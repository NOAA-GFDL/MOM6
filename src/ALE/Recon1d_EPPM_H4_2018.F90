! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with h4 interpolation for edges (2018 version) and
!! extrapolation in the first and last cells
!!
!! This extends EPPM_H4_2019 to use the numerical expressions that predate a 2019 refactoring, as
!! PPM_H4_2018 extends PPM_H4_2019.
!!
!! This reproduces the OM4-era PPM_H4 scheme with boundary extrapolation (REMAP_BOUNDARY_EXTRAP=True)
!! and an answer date before 20190101. It requires at least four cells (see min_cells()).
module Recon1d_EPPM_H4_2018

use PPM_functions, only : PPM_reconstruction, PPM_boundary_extrapolation
use regrid_edge_values, only : edge_values_explicit_h4
use Recon1d_EPPM_H4_2019, only : EPPM_H4_2019

implicit none ; private

public EPPM_H4_2018

!> PPM reconstruction following White and Adcroft, 2008, with extrapolation in the boundary cells
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_eppm_h4_2019.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.average()
!! - f()                    -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.f()
!! - dfdx()                 -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()           -> recon1d_eppm_h4_2019.unit_tests()
!! - destroy()              -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.destroy()
!! - set_PCM_cells()        -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.init()
!! - reconstruct_parent()   -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.reconstruct()
!! - min_cells()            -> recon1d_eppm_h4_2019           -> recon1d_ppm_h4_2019.four_cells()
type, extends (EPPM_H4_2019) :: EPPM_H4_2018

contains
  !> Implementation of the EPPM_H4_2018 reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct

end type EPPM_H4_2018

contains

!> Calculate a 1D EPPM_H4_2018 reconstruction based on h(:) and u(:)
!!
!! This is the EPPM_H4_2019 reconstruction with the expressions that reproduce
!! REMAPPING_SCHEME="PPM_H4" with boundary extrapolation and an answer date before 20190101.
subroutine reconstruct(this, h, u)
  class(EPPM_H4_2018), intent(inout) :: this !< This reconstruction
  real,                intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,                intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: edge_values(this%n,2) ! Edge values [A]
  real :: ppoly_coef(this%n,3)  ! Polynomial coefficients [A]
  integer :: k, n

  n = this%n

  call edge_values_explicit_h4( n, h(1:n), u(1:n), edge_values, this%h_neglect_edge, &
                                answer_date=20180101 )
  call PPM_reconstruction( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect, &
                           answer_date=20180101 )
  call PPM_boundary_extrapolation( n, h(1:n), u(1:n), edge_values, ppoly_coef, this%h_neglect )

  ! Store reconstruction
  do k = 1, n
    this%u_mean(k) = u(k)
    this%ul(k) = edge_values(k,1)
    this%ur(k) = edge_values(k,2)
  enddo

end subroutine reconstruct

end module Recon1d_EPPM_H4_2018
