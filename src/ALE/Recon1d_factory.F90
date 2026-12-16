! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Creates 1D reconstructions, by name, for a column of a given number of cells
!!
!! This module also provides the base class, Recon1d, and all of the Recon1d classes, so that it is
!! the single point of access to the 1D reconstructions for other code.
module Recon1d_factory

use MOM_error_handler, only : MOM_error, FATAL
use MOM_string_functions, only : uppercase
use Recon1d_type, only : Recon1d
use Recon1d_PCM, only : PCM
use Recon1d_PLM_CW, only : PLM_CW
use Recon1d_PLM_hybgen, only : PLM_hybgen
use Recon1d_PLM_hybgen_poly, only : PLM_hybgen_poly
use Recon1d_EPLM_hybgen_poly, only : EPLM_hybgen_poly
use Recon1d_PLM_CWK, only : PLM_CWK
use Recon1d_MPLM_CWK, only : MPLM_CWK
use Recon1d_EMPLM_CWK, only : EMPLM_CWK
use Recon1d_MPLM_WA, only : MPLM_WA
use Recon1d_EMPLM_WA, only : EMPLM_WA
use Recon1d_MPLM_WA_poly, only : MPLM_WA_poly
use Recon1d_EMPLM_WA_poly, only : EMPLM_WA_poly
use Recon1d_PPM_CW, only : PPM_CW
use Recon1d_PPM_hybgen, only : PPM_hybgen
use Recon1d_PPM_hybgen_v1, only : PPM_hybgen_v1
use Recon1d_PPM_CWK, only : PPM_CWK
use Recon1d_EPPM_CWK, only : EPPM_CWK
use Recon1d_PPM_H4_2019, only : PPM_H4_2019
use Recon1d_PPM_H4_2018, only : PPM_H4_2018
use Recon1d_EPPM_H4_2019, only : EPPM_H4_2019
use Recon1d_EPPM_H4_2018, only : EPPM_H4_2018
use Recon1d_EPPM_hybgen_v1, only : EPPM_hybgen_v1
use Recon1d_PLM_WLS, only : PLM_WLS

implicit none ; private

public new_recon1d, recon1d_follows_om4_options, recon1d_uses_boundary_extrapolation
public Recon1d
public PCM, PLM_CW, PLM_hybgen, PLM_hybgen_poly, EPLM_hybgen_poly, PLM_CWK, MPLM_CWK, EMPLM_CWK
public MPLM_WA, EMPLM_WA, MPLM_WA_poly, EMPLM_WA_poly, PLM_WLS
public PPM_CW, PPM_hybgen, PPM_hybgen_v1, PPM_CWK, EPPM_CWK, PPM_H4_2019, PPM_H4_2018
public EPPM_H4_2019, EPPM_H4_2018, EPPM_hybgen_v1

contains

!> Allocates and initializes the reconstruction named by scheme for a column of n cells
!!
!! The classes that reproduce OM4-era schemes are replaced, for short columns, by the classes
!! that reproduce the simpler schemes that build_reconstructions_1d() uses in their place.
!! For n=1, build_reconstructions_1d() uses PCM whereas MPLM_WA_poly is used here; the two are
!! equivalent because MPLM_WA_poly uses PCM in boundary cells.
!! For C_MPLM_WA_POLY, C_PLM_HYBGEN_POLY, C_PPM_H4_2019, C_PPM_H4_2018 and C_PPM_HYBGEN_V1, the
!! classes also depend on the boundary extrapolation option, and for C_PPM_HYBGEN_V1 on the answer
!! date, as the schemes that build_reconstructions_1d() uses do, so this reconstruction is created
!! again if those options change.
subroutine new_recon1d(recon, scheme, n, h_neglect, h_neglect_edge, boundary_extrapolation, answer_date)
  class(Recon1d), pointer, intent(out) :: recon  !< The new reconstruction
  character(len=*),        intent(in)  :: scheme !< The name of the reconstruction, e.g. "C_PPM_CW"
  integer,                 intent(in)  :: n      !< Number of cells in the column
  real,          optional, intent(in)  :: h_neglect !< A negligibly small width used in cell
                                                    !! reconstructions [H]
  real,          optional, intent(in)  :: h_neglect_edge !< A negligibly small width used in edge
                                                    !! value estimates by the classes that reproduce
                                                    !! OM4-era schemes [H]
  logical,       optional, intent(in)  :: boundary_extrapolation !< If true, use the classes that
                                                    !! extrapolate in the boundary cells to reproduce
                                                    !! an OM4-era scheme that does so. This is only
                                                    !! used by the schemes for which
                                                    !! recon1d_uses_boundary_extrapolation() is true;
                                                    !! false by default.
  integer,       optional, intent(in)  :: answer_date !< The vintage of the OM4-era expressions to
                                                    !! reproduce. This is only used for C_PPM_HYBGEN_V1;
                                                    !! 99991231 by default.
  ! Local variables
  character(len=12) :: n_str ! n, as a label
  logical :: extrap ! If true, use the classes that extrapolate in the boundary cells
  integer :: date ! The vintage of the OM4-era expressions to reproduce

  extrap = .false. ; if (present(boundary_extrapolation)) extrap = boundary_extrapolation
  date = 99991231 ; if (present(answer_date)) date = answer_date

  select case ( uppercase(trim(scheme)) )
    case ("C_PCM")
      allocate( PCM :: recon )
    case ("C_PLM_CW")
      allocate( PLM_CW :: recon )
    case ("C_PLM_HYBGEN")
      allocate( PLM_hybgen :: recon )
    case ("C_PLM_HYBGEN_POLY")
      if (n <= 3 .and. extrap) then ! As for PLM_HYBGEN with extrapolation in build_reconstructions_1d()
        allocate( EMPLM_WA_poly :: recon )
      elseif (n <= 3) then ! As for PLM_HYBGEN in build_reconstructions_1d() (PCM at n=1)
        allocate( MPLM_WA_poly :: recon )
      elseif (extrap) then
        allocate( EPLM_hybgen_poly :: recon )
      else
        allocate( PLM_hybgen_poly :: recon )
      endif
    case ("C_MPLM_WA")
      allocate( MPLM_WA :: recon )
    case ("C_EMPLM_WA")
      allocate( EMPLM_WA :: recon )
    case ("C_MPLM_WA_POLY") ! As for PLM in build_reconstructions_1d()
      if (extrap) then
        allocate( EMPLM_WA_poly :: recon )
      else
        allocate( MPLM_WA_poly :: recon )
      endif
    case ("C_EMPLM_WA_POLY")
      allocate( EMPLM_WA_poly :: recon )
    case ("C_PLM_CWK")
      allocate( PLM_CWK :: recon )
    case ("C_MPLM_CWK")
      allocate( MPLM_CWK :: recon )
    case ("C_EMPLM_CWK")
      allocate( EMPLM_CWK :: recon )
    case ("C_PPM_CW")
      allocate( PPM_CW :: recon )
    case ("C_PPM_HYBGEN")
      allocate( PPM_hybgen :: recon )
    case ("C_PPM_HYBGEN_V1") ! As for PPM_HYBGEN in build_reconstructions_1d(), including its use of
                             ! boundary extrapolation and of the answer date for four cells
      if (n <= 3 .and. extrap) then ! PLM with extrapolation (PCM at n=1)
        allocate( EMPLM_WA_poly :: recon )
      elseif (n <= 3) then ! PLM (PCM at n=1)
        allocate( MPLM_WA_poly :: recon )
      elseif (n == 4 .and. date < 20190101 .and. extrap) then ! PPM_H4 with 2018 answers and extrapolation
        allocate( EPPM_H4_2018 :: recon )
      elseif (n == 4 .and. date < 20190101) then ! PPM_H4 with 2018 answers
        allocate( PPM_H4_2018 :: recon )
      elseif (n == 4 .and. extrap) then ! PPM_H4 with extrapolation
        allocate( EPPM_H4_2019 :: recon )
      elseif (n == 4) then ! PPM_H4
        allocate( PPM_H4_2019 :: recon )
      elseif (extrap) then
        allocate( EPPM_hybgen_v1 :: recon )
      else
        allocate( PPM_hybgen_v1 :: recon )
      endif
    case ("C_PPM_CWK")
      allocate( PPM_CWK :: recon )
    case ("C_EPPM_CWK")
      allocate( EPPM_CWK :: recon )
    case ("C_PPM_H4_2019")
      if (n <= 3 .and. extrap) then ! As for PPM_H4 with extrapolation in build_reconstructions_1d()
        allocate( EMPLM_WA_poly :: recon )
      elseif (n <= 3) then ! As for PPM_H4 in build_reconstructions_1d() (PCM at n=1)
        allocate( MPLM_WA_poly :: recon )
      elseif (extrap) then
        allocate( EPPM_H4_2019 :: recon )
      else
        allocate( PPM_H4_2019 :: recon )
      endif
    case ("C_PPM_H4_2018")
      if (n <= 3 .and. extrap) then ! As for PPM_H4 with extrapolation in build_reconstructions_1d()
        allocate( EMPLM_WA_poly :: recon )
      elseif (n <= 3) then ! As for PPM_H4 in build_reconstructions_1d() (PCM at n=1)
        allocate( MPLM_WA_poly :: recon )
      elseif (extrap) then
        allocate( EPPM_H4_2018 :: recon )
      else
        allocate( PPM_H4_2018 :: recon )
      endif
    case ("C_EPPM_H4_2019")
      if (n <= 3) then ! As for PPM_H4 with extrapolation in build_reconstructions_1d() (PCM at n=1)
        allocate( EMPLM_WA_poly :: recon )
      else
        allocate( EPPM_H4_2019 :: recon )
      endif
    case ("C_EPPM_H4_2018")
      if (n <= 3) then ! As for PPM_H4 with extrapolation in build_reconstructions_1d() (PCM at n=1)
        allocate( EMPLM_WA_poly :: recon )
      else
        allocate( EPPM_H4_2018 :: recon )
      endif
    case ("C_PLM_WLS")
      allocate( PLM_WLS :: recon )
    case default
      call MOM_error(FATAL, "Recon1d_factory, new_recon1d: "//&
           "Unrecognized reconstruction scheme ("//trim(scheme)//").")
  end select

  if (n < recon%min_cells()) then
    write(n_str,'(i0)') n
    call MOM_error(FATAL, "Recon1d_factory, new_recon1d: "//trim(scheme)//&
         " can not be used for a column of "//trim(n_str)//" cells.")
  endif

  call recon%init(n, h_neglect=h_neglect)
  if (present(h_neglect_edge)) recon%h_neglect_edge = h_neglect_edge

  ! Only the reconstructions that reproduce the OM4-era schemes follow the OM4-era remapping options.
  ! This includes the reconstructions used for short columns.
  recon%follows_om4_options = recon1d_follows_om4_options(scheme)

end subroutine new_recon1d

!> Returns true if the reconstruction named by scheme reproduces an OM4-era scheme, and so follows
!! the OM4-era remapping options (the OM4-era sub-cell remapping and bounding of the sub-cells)
logical function recon1d_follows_om4_options(scheme)
  character(len=*), intent(in) :: scheme !< The name of the reconstruction, e.g. "C_PPM_CW"

  select case ( uppercase(trim(scheme)) )
    case ("C_PCM", "C_MPLM_WA_POLY", "C_EMPLM_WA_POLY", "C_PLM_HYBGEN_POLY", &
          "C_PPM_H4_2019", "C_PPM_H4_2018", "C_EPPM_H4_2019", "C_EPPM_H4_2018", "C_PPM_HYBGEN_V1")
      recon1d_follows_om4_options = .true.
    case default
      recon1d_follows_om4_options = .false.
  end select

end function recon1d_follows_om4_options

!> Returns true if the reconstruction named by scheme reproduces an OM4-era scheme that depends on the
!! boundary extrapolation option, so that new_recon1d() uses its boundary_extrapolation argument.
!! The other reconstructions either always or never extrapolate in the boundary cells, as their names say.
logical function recon1d_uses_boundary_extrapolation(scheme)
  character(len=*), intent(in) :: scheme !< The name of the reconstruction, e.g. "C_PPM_CW"

  select case ( uppercase(trim(scheme)) )
    case ("C_MPLM_WA_POLY", "C_PLM_HYBGEN_POLY", "C_PPM_H4_2019", "C_PPM_H4_2018", "C_PPM_HYBGEN_V1")
      recon1d_uses_boundary_extrapolation = .true.
    case default
      recon1d_uses_boundary_extrapolation = .false.
  end select

end function recon1d_uses_boundary_extrapolation

end module Recon1d_factory
