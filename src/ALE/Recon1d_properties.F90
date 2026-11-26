! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Generic property tests of 1D reconstructions
!!
!! The tests are written once, against the public interface of class(Recon1d), and apply to all
!! reconstructions. Which properties are tested is declared by each reconstruction through its
!! claims_* flags, which are set by its init(). The reconstructions declare their properties,
!! and the generic tests of them, with their reporting through numerical_testing_type, are here.
module Recon1d_properties

use numerical_testing_type, only : testing
use Recon1d_type, only : Recon1d

implicit none ; private

public check_properties

contains

!> Runs the generic property tests that apply to all reconstructions and returns True for
!! any fails, False otherwise
!!
!! The claimed properties are tested, which is so far only reflection.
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

  call random_seed( put=saved_seed )

  check_properties = test%summarize( trim(label)//':check_properties' )

end function check_properties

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

end module Recon1d_properties
