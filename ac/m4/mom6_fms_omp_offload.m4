dnl MOM6_FMS_OMP_OFFLOAD
dnl
dnl Test the selected FMS group-update interface using MOM6's real precision.
dnl Call after FMS module discovery and real-kind configuration.
dnl
AC_DEFUN([MOM6_FMS_OMP_OFFLOAD], [
  AC_REQUIRE([AC_PROG_FC])
  AC_LANG_PUSH([Fortran])
  AC_CACHE_CHECK(
    [whether FMS group updates accept omp_offload],
    [mom6_cv_fms_omp_offload], [
      AC_COMPILE_IFELSE([dnl
        AC_LANG_PROGRAM([], [dnl
dnl ----
      use mpp_domains_mod, only: domain2D, mpp_group_update_type
      use mpp_domains_mod, only: mpp_do_group_update
      implicit none
      type(domain2D) :: domain
      type(mpp_group_update_type) :: group
      real :: d_type

      call mpp_do_group_update(group, domain, d_type, omp_offload=.true.)
dnl ----
        ])dnl
      ], [
        mom6_cv_fms_omp_offload=yes
      ], [
        mom6_cv_fms_omp_offload=no
      ])
    ]
  )
  AS_IF([test "$mom6_cv_fms_omp_offload" = yes], [
    AC_DEFINE([HAVE_FMS_OMP_OFFLOAD], [1],
      [Define if FMS group updates accept omp_offload.])
  ])
  AC_LANG_POP([Fortran])
])
