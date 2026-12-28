! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Polynomial functions
module polynomial_functions

use MOM_error_handler, only : MOM_error, FATAL

implicit none ; private

public :: evaluation_polynomial, integration_polynomial, first_derivative_polynomial, average_value_ppoly

! Identifiers of the forms of polynomial integrated by average_value_ppoly()
integer, parameter, public :: INTEGRATION_PCM = 0  !< Piecewise Constant Method
integer, parameter, public :: INTEGRATION_PLM = 1  !< Piecewise Linear Method
integer, parameter, public :: INTEGRATION_PPM = 3  !< Piecewise Parabolic Method
integer, parameter, public :: INTEGRATION_PQM = 5  !< Piecewise Quartic Method

contains

!> Pointwise evaluation of a polynomial in arbitrary units [A] at x
!!
!! The polynomial is defined by the coefficients contained in the
!! array of the same name, as follows: C(1) + C(2)x + C(3)x^2 + C(4)x^3 + ...
!! where C refers to the array 'coeff'.
!! The number of coefficients is given by ncoef and x
!! is the coordinate where the polynomial is to be evaluated.
real function evaluation_polynomial( coeff, ncoef, x )
  real, dimension(:), intent(in) :: coeff !< The coefficients of the polynomial, in units that
                                          !! vary with the index k as [A H^(k-1)]
  integer,            intent(in) :: ncoef !< The number of polynomial coefficients
  real,               intent(in) :: x     !< The position at which to evaluate the polynomial
                                          !! in arbitrary thickness units [H]
  ! Local variables
  integer :: k
  real    :: f    ! value of polynomial at x in arbitrary units [A]

  f = 0.0
  do k = 1,ncoef
    f = f + coeff(k) * ( x**(k-1) )
  enddo

  evaluation_polynomial = f

end function evaluation_polynomial

!> Calculates the first derivative of a polynomial evaluated in arbitrary units of [A H-1]
!! at a point x
!!
!! The polynomial is defined by the coefficients contained in the
!! array of the same name, as follows: C(1) + C(2)x + C(3)x^2 + C(4)x^3 + ...
!! where C refers to the array 'coeff'.
!! The number of coefficients is given by ncoef and x
!! is the coordinate where the polynomial's derivative is to be evaluated.
real function first_derivative_polynomial( coeff, ncoef, x )
  real, dimension(:), intent(in) :: coeff !< The coefficients of the polynomial, in units that
                                          !! vary with the index k as [A H^(k-1)]
  integer,            intent(in) :: ncoef !< The number of polynomial coefficients
  real, intent(in)               :: x     !< The position at which to evaluate the derivative
                                          !! in arbitrary thickness units [H]
  ! Local variables
  integer                               :: k
  real                                  :: f    ! value of the derivative at x in [A H-1]

  f = 0.0
  do k = 2,ncoef
    f = f + REAL(k-1)*coeff(k) * ( x**(k-2) )
  enddo

  first_derivative_polynomial = f

end function first_derivative_polynomial

!> Exact integration of polynomial of degree npoly in arbitrary units of [A H]
!!
!! The array of coefficients (Coeff) must be of size npoly+1.
real function integration_polynomial( xi0, xi1, Coeff, npoly )
  real,               intent(in) :: xi0   !< The lower bound of the integral in arbitrary
                                          !! thickness units [H]
  real,               intent(in) :: xi1   !< The upper bound of the integral in arbitrary
                                          !! thickness units [H]
  real, dimension(:), intent(in) :: Coeff !< The coefficients of the polynomial, in units that
                                          !! vary with the index k as [A H^(k-1)]
  integer,            intent(in) :: npoly !< The degree of the polynomial
  ! Local variables
  integer :: k
  real    :: integral  ! The integral of the polynomial over the specified range in [A H]

  integral = 0.0

  do k = 1,npoly+1
    integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
  enddo
!
!One non-answer-changing way of unrolling the above is:
!  k=1
!  integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
!  if (npoly>=1) then
!    k=2
!    integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
!  endif
!  if (npoly>=2) then
!    k=3
!    integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
!  endif
!  if (npoly>=3) then
!    k=4
!    integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
!  endif
!  if (npoly>=4) then
!    k=5
!    integral = integral + Coeff(k) * (xi1**k - xi0**k) / real(k)
!  endif
!
  integration_polynomial = integral

end function integration_polynomial

!> Returns the average value of a reconstruction within a single source cell, i0,
!! between the non-dimensional positions xa and xb (xa<=xb) with dimensional
!! separation dh.
real function average_value_ppoly( n0, u0, ppoly0_E, ppoly0_coefs, method, i0, xa, xb)
  integer,       intent(in)    :: n0     !< Number of cells in source grid
  real,          intent(in)    :: u0(n0) !< Cell means [A]
  real,          intent(in)    :: ppoly0_E(n0,2)    !< Edge value of polynomial [A]
  real,          intent(in)    :: ppoly0_coefs(:,:) !< Coefficients of polynomial [A]
  integer,       intent(in)    :: method !< Remapping scheme to use
  integer,       intent(in)    :: i0     !< Source cell index
  real,          intent(in)    :: xa     !< Non-dimensional start position within source cell [nondim]
  real,          intent(in)    :: xb     !< Non-dimensional end position within source cell [nondim]
  ! Local variables
  real :: u_ave                 ! The average value of the polynomial over the specified range [A]
  real :: xapxb                 ! A sum of fracional positions [nondim]
  real :: mx, Ya, Yb, my        ! Various fractional positions [nondim]
  real :: xa_2, xb_2            ! Squared fractional positions [nondim]
  real :: xa2pxb2,  xa2b2ab, Ya2b2ab  ! Sums of squared fractional positions [nondim]
  real :: a_L, a_R, u_c, a_c    ! Values of the polynomial at various locations [A]
  real, parameter :: r_3 = 1.0/3.0 ! Used in evaluation of integrated polynomials [nondim]

  u_ave = 0. ! Avoids warnings about "potentially unset values"; u_ave is always calculated for legitimate schemes
  if (xb > xa) then
    select case ( method )
      case ( INTEGRATION_PCM )
        u_ave = u0(i0)
      case ( INTEGRATION_PLM )
        u_ave = (                                           &
            ppoly0_coefs(i0,1)                       &
          + ppoly0_coefs(i0,2) * 0.5 * ( xb + xa ) )
      case ( INTEGRATION_PPM )
        mx = 0.5 * ( xa + xb )
        a_L = ppoly0_E(i0, 1)
        a_R = ppoly0_E(i0, 2)
        u_c = u0(i0)
        a_c = 0.5 * ( ( u_c - a_L ) + ( u_c - a_R ) ) ! a_6 / 6
        if (mx<0.5) then
          ! This integration of the PPM reconstruction is expressed in distances from the left edge
          xa2b2ab = (xa*xa+xb*xb)+xa*xb
          u_ave = a_L + ( ( a_R - a_L ) * mx &
                          + a_c * ( 3. * ( xb + xa ) - 2.*xa2b2ab ) )
        else
          ! This integration of the PPM reconstruction is expressed in distances from the right edge
          Ya = 1. - xa
          Yb = 1. - xb
          my = 0.5 * ( Ya + Yb )
          Ya2b2ab = (Ya*Ya+Yb*Yb)+Ya*Yb
          u_ave = a_R  + ( ( a_L - a_R ) * my &
                           + a_c * ( 3. * ( Yb + Ya ) - 2.*Ya2b2ab ) )
        endif
      case ( INTEGRATION_PQM )
        xa_2 = xa*xa
        xb_2 = xb*xb
        xa2pxb2 = xa_2 + xb_2
        xapxb = xa + xb
        u_ave = (                                                                               &
              ppoly0_coefs(i0,1)                                                         &
          + ( ppoly0_coefs(i0,2) * 0.5 * ( xapxb )                                       &
          + ( ppoly0_coefs(i0,3) * r_3 * ( xa2pxb2 + xa*xb )                             &
          + ( ppoly0_coefs(i0,4) * 0.25* ( xa2pxb2 * xapxb )                             &
          +   ppoly0_coefs(i0,5) * 0.2 * ( ( xb*xb_2 + xa*xa_2 ) * xapxb + xa_2*xb_2 ) ) ) ) )
      case default
        call MOM_error( FATAL, 'The selected integration method is invalid' )
    end select
  else ! dh == 0.
    select case ( method )
      case ( INTEGRATION_PCM )
        u_ave =        ppoly0_coefs(i0,1)
      case ( INTEGRATION_PLM )
       !u_ave =        ppoly0_coefs(i0,1)   &
       !      + xa *   ppoly0_coefs(i0,2)
        a_L = ppoly0_E(i0, 1)
        a_R = ppoly0_E(i0, 2)
        Ya = 1. - xa
        if (xa < 0.5) then
          u_ave = a_L + xa * ( a_R - a_L )
        else
          u_ave = a_R + Ya * ( a_L - a_R )
        endif
      case ( INTEGRATION_PPM )
       !u_ave =        ppoly0_coefs(i0,1)   &
       !      + xa * ( ppoly0_coefs(i0,2)   &
       !      + xa *   ppoly0_coefs(i0,3) )
        a_L = ppoly0_E(i0, 1)
        a_R = ppoly0_E(i0, 2)
        u_c = u0(i0)
        a_c = 3. * ( ( u_c - a_L ) + ( u_c - a_R ) ) ! a_6
        Ya = 1. - xa
        if (xa < 0.5) then
          u_ave = a_L + xa * ( ( a_R - a_L ) + a_c * Ya )
        else
          u_ave = a_R + Ya * ( ( a_L - a_R ) + a_c * xa )
        endif
      case ( INTEGRATION_PQM )
        u_ave =        ppoly0_coefs(i0,1)   &
              + xa * ( ppoly0_coefs(i0,2)   &
              + xa * ( ppoly0_coefs(i0,3)   &
              + xa * ( ppoly0_coefs(i0,4)   &
              + xa *   ppoly0_coefs(i0,5) ) ) )
      case default
        u_ave = 0.
        call MOM_error( FATAL, 'The selected integration method is invalid' )
    end select
  endif
  average_value_ppoly = u_ave

end function average_value_ppoly

!> \namespace polynomial_functions
!!
!! Date of creation: 2008.06.12
!! L. White
!!
!! This module contains routines that handle polynomials.

end module polynomial_functions
