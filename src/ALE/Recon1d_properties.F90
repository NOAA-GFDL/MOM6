! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Generic property tests of 1D reconstructions
!!
!! The tests are written once, against the public interface of class(Recon1d), and apply to all
!! reconstructions. Which properties are tested is declared by each reconstruction through its
!! claims_* flags, and the consistency checks that apply through its check_* flags and
!! check_reconstruction(). The flags are set by its init(). The reconstructions declare their
!! properties, and the generic tests of them, with their reporting through
!! numerical_testing_type, are here.
module Recon1d_properties

use numerical_testing_type, only : testing
use Recon1d_type, only : Recon1d

implicit none ; private

public check_properties

contains

!> Runs the generic property tests that apply to all reconstructions and returns True for
!! any fails, False otherwise
!!
!! The claimed properties (reflection, h scaling and u scaling) are tested, followed by
!! set_PCM_cells() and the reconstruction's own consistency checks, check_reconstruction(),
!! which apply to all reconstructions.
!!
!! Each property is only tested if the reconstruction claims it. Since the claims are set by
!! init(), the reconstruction must have been initialized. The state of the reconstruction is
!! replaced, and the state of the random number generator is restored on return. Assumes single
!! process/thread context.
logical function check_properties(recon, verbose, stdout, stderr, label)
  class(Recon1d),   intent(inout) :: recon   !< The reconstruction to test
  logical,          intent(in)    :: verbose !< True, if verbose
  integer,          intent(in)    :: stdout  !< I/O channel for stdout
  integer,          intent(in)    :: stderr  !< I/O channel for stderr
  character(len=*), intent(in)    :: label   !< Label for the summary, usually the name of the scheme
  ! Local variables
  type(testing) :: test ! Convenience functions
  integer :: seed_size ! Number of integers used by seed
  integer, allocatable :: seed(:), saved_seed(:) ! Random number seeds
  integer :: n ! Number of cells in a test column
  character(len=8) :: n_str ! n as a string
  integer, parameter :: h_scale_exp(6) = (/ -60, -30, -10, 10, 30, 60 /) ! Exponents of 2 by
                        ! which to scale the thicknesses
  integer, parameter :: u_scale_exp(5) = (/ -60, -10, 0, 10, 60 /) ! Exponents of 2 by which
                        ! to scale the cell means, with both signs
  real :: u_scale ! Factor by which to scale the cell means [nondim]
  logical :: fails ! True if any column fails
  integer :: m ! Index into h_scale_exp or u_scale_exp
  integer :: sgn ! Sign of u_scale

  call test%set( verbose=verbose, stdout=stdout, stderr=stderr )

  ! The claims are not set until init() has been called
  if (.not. recon%is_initialized) then
    call test%test( .true., 'initialized before check_properties()' )
    check_properties = test%summarize( trim(label)//':check_properties' )
    return
  endif

  call random_seed( size=seed_size )
  allocate( seed(seed_size), saved_seed(seed_size) )
  call random_seed( get=saved_seed )
  seed(:) = 102030405 ! Repeatable sequences
  call random_seed( put=seed )

  ! Columns range from the fewest cells the reconstruction can be used for, min_cells(), to 12
  if (recon%claims_reflection) then
    do n = recon%min_cells(), 12
      write(n_str,'(i0)') n
      call test%test( test_reflection(recon, n, 100, stdout), 'reflection, n='//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  if (recon%claims_h_scaling) then
    do m = 1, size(h_scale_exp)
      write(n_str,'(i0)') h_scale_exp(m)
      fails = .false.
      do n = recon%min_cells(), 12
        if (test_h_scaling(recon, n, 20, 2.**h_scale_exp(m), stdout)) fails = .true.
      enddo
      call test%test( fails, 'h scaling by 2**'//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  if (recon%claims_u_scaling) then
    do sgn = -1, 1, 2
      do m = 1, size(u_scale_exp)
        if (sgn == 1 .and. u_scale_exp(m) == 0) cycle ! Scaling by 1 is not a test
        u_scale = real(sgn) * 2.**u_scale_exp(m)
        write(n_str,'(i0)') u_scale_exp(m)
        fails = .false.
        do n = recon%min_cells(), 12
          if (test_u_scaling(recon, n, 20, u_scale, stdout)) fails = .true.
        enddo
        if (sgn == 1) then
          call test%test( fails, 'u scaling by 2**'//trim(n_str) )
        else
          call test%test( fails, 'u scaling by -2**'//trim(n_str) )
        endif
      enddo
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  fails = .false.
  do n = recon%min_cells(), 12
    if (test_PCM_cells(recon, n, 20, stdout)) fails = .true.
  enddo
  call test%test( fails, 'PCM in indicated cells' )

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_consistency(recon, n, 300, stdout), 'consistency, n='//trim(n_str) )
  enddo

  call random_seed( put=saved_seed )

  check_properties = test%summarize( trim(label)//':check_properties' )

end function check_properties

!> Returns true if check_reconstruction() finds an inconsistency in the reconstruction of any of
!! niter random columns
!!
!! The columns have random cell means, and random thicknesses of which about 5% are zero.
logical function test_consistency(recon, n, niter, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_consistency = .false.
  do iter = 1, niter
    call random_number( h ) ! In range 0-1
    h(:) = max(0., h(:) - 0.05) ! Make 5% of values equal to zero
    call random_number( u ) ! In range 0-1

    call recon%reconstruct(h, u)
    if (recon%check_reconstruction(h, u)) then ! Write the details of the first fail only
      test_consistency = .true.
      write(stdout,'(a,i0)') 'test_consistency: iter=', iter
      write(stdout,*) ' h=', h
      write(stdout,*) ' u=', u
      write(stdout,*) ' f at left edges=', (recon%f(k, 0.), k=1,n)
      write(stdout,*) ' f at right edges=', (recon%f(k, 1.), k=1,n)
      exit
    endif
  enddo

end function test_consistency

!> Returns true if the reconstruction of a reflected column is not, bitwise, the reflection of
!! the reconstruction of the original column
!!
!! The column has random cell means, and thicknesses that are either zero (5%) or 1, 1/2, 1/4
!! or 1/8. Using powers of two for the thicknesses avoids round-off that depends on the order of
!! operations in calculating, for example, ratios of thicknesses or weighted sums. The
!! reconstruction, f, its derivative, dfdx, and averages are compared at dyadic positions, x,
!! within each cell so that the reflected position, 1-x, is exact. Unlike the reflection test
!! of the full remapping in MOM_remapping, this includes the whole-cell average and averages
!! over intervals centered on x=1/2.
logical function test_reflection(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this   !< This reconstruction
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the reflected column
  real :: h(n), hr(n) ! Thicknesses of the column and its reflection [H]
  real :: u(n), ur(n) ! Cell means of the column and its reflection [A]
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_r(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original
                           ! column, and the same for the reflected column with the sign of
                           ! dfdx reversed [A]
  integer :: iter, k, kr, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_reflection = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        h(k) = 2.**(-int(4.*r))
      endif
    enddo
    call random_number( u )
    hr(:) = h(n:1:-1)
    ur(:) = u(n:1:-1)

    call this%reconstruct(h, u)
    call that%reconstruct(hr, ur)

    do k = 1, n
      kr = n + 1 - k
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_r(:) = (/ that%f(kr, 1. - xa), - that%dfdx(kr, 1. - xa), that%average(kr, 1. - xb, 1. - xa) /)
          if (any( val(:) /= val_r(:) )) then ! Write the details of the first fail only
            test_reflection = .true.
            write(stdout,'(a,i0,a,i0,a,f5.3,a,f5.3)') 'test_reflection: iter=', iter, ' k=', k, &
                  ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' f, dfdx, average=', val
            write(stdout,*) ' for reflected column=', val_r
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_reflection

!> Returns true if set_PCM_cells() does not replace the reconstruction with PCM in the
!! indicated cells, or changes it in the other cells
!!
!! In the indicated cells, f() and average() must return the cell mean exactly and dfdx() must
!! return zero, which is what the OM4-era build_reconstructions_1d() does with PCM_cell.
logical function test_PCM_cells(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction with PCM in some cells
  real, parameter :: h_neglect = 1.e-30 ! A negligible thickness [H]
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  logical :: PCM_cell(n) ! True in the cells that are to use PCM
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_p(3) ! f(xa), dfdx(xa) and the average from xa to xb, without and with
                           ! PCM in the indicated cells [A], [A], [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect)

  test_PCM_cells = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
      call random_number( r )
      PCM_cell(k) = (r < 0.3)
    enddo
    call random_number( u )

    call this%reconstruct(h, u)
    call that%reconstruct(h, u)
    call that%set_PCM_cells(PCM_cell)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          if (PCM_cell(k)) then
            val(:) = (/ u(k), 0., u(k) /)
          else
            val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          endif
          val_p(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_p(:) )) then ! Write the details of the first fail only
            test_PCM_cells = .true.
            write(stdout,'(a,i0,a,i0,a,l1,a,f5.3,a,f5.3)') 'test_PCM_cells: iter=', iter, &
                  ' k=', k, ' PCM_cell=', PCM_cell(k), ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' PCM_cell=', PCM_cell
            write(stdout,*) ' expected f, dfdx, average=', val
            write(stdout,*) ' with set_PCM_cells()=', val_p
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_PCM_cells

!> Returns true if the reconstruction of a column is not, bitwise, the same as that of the column
!! with thicknesses, and h_neglect, scaled by h_scale
!!
!! This is the property needed for the dimensional rescaling of thickness (as in test.dim.h) to
!! leave answers unchanged. The column has random cell means, and random thicknesses of which
!! 5% are zero. Scaling by a power of two is exact so that any difference is a dependence of the
!! reconstruction, or its evaluation, on the units of thickness. Since f(), dfdx() and average()
!! are functions of the non-dimensional position within a cell, they are compared unscaled.
!! h_neglect is scaled with the thicknesses because it is a thickness: with h_neglect fixed, the
!! property holds only where h_neglect is negligible compared with the thicknesses.
logical function test_h_scaling(this, n, niter, h_scale, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  real,           intent(in)    :: h_scale !< Factor by which to scale thicknesses, a power of 2 [nondim]
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the scaled column
  real, parameter :: h_neglect = 1.e-30 ! A negligible thickness [H]
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb, for the original and
                           ! scaled columns [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect*h_scale)

  test_h_scaling = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
    enddo
    call random_number( u )

    call this%reconstruct(h, u)
    call that%reconstruct(h_scale * h, u)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
            test_h_scaling = .true.
            write(stdout,'(a,es8.1,a,i0,a,i0,a,f5.3,a,f5.3)') 'test_h_scaling: h_scale=', h_scale, &
                  ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' f, dfdx, average=', val
            write(stdout,*) ' for scaled column=', val_s
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_h_scaling

!> Returns true if the reconstruction of a column with cell means scaled by u_scale is not,
!! bitwise, the reconstruction of the original column scaled by u_scale
!!
!! u_scale is a positive or negative power of two, so that scaling, and changing sign, are exact
!! and any difference is a dependence of the reconstruction on the units or sign of the cell
!! means, for example through a limiter that treats maxima and minima differently. The column has
!! random cell means, of both signs, and random thicknesses of which 5% are zero.
logical function test_u_scaling(this, n, niter, u_scale, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  real,           intent(in)    :: u_scale !< Factor by which to scale cell means, a positive or
                                           !! negative power of 2 [nondim]
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the scaled column
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original column
                           ! scaled by u_scale, and for the scaled column [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_u_scaling = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
    enddo
    call random_number( u )
    u(:) = 2. * u(:) - 1.

    call this%reconstruct(h, u)
    call that%reconstruct(h, u_scale * u)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = u_scale * (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
            test_u_scaling = .true.
            write(stdout,'(a,es9.1,a,i0,a,i0,a,f5.3,a,f5.3)') 'test_u_scaling: u_scale=', u_scale, &
                  ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' scaled f, dfdx, average=', val
            write(stdout,*) ' for scaled column=', val_s
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_u_scaling

end module Recon1d_properties
