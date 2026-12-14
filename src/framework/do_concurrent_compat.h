#ifndef DO_CONCURRENT_COMPAT_H_
#define DO_CONCURRENT_COMPAT_H_

! Assume support for locality and reduction clauses unless the build disables them.
!
! The fallback deliberately retains do concurrent (F2008) while omitting
! unsupported locality (F2018) and reduction (F2023) clauses, so that older GNU
! Fortran compilers can still build MOM6.  It is a compatibility compromise,
! not an implementation of the omitted clauses.
!
! Omitting these clauses does not force serial execution.  Compiler options
! that parallelize these loops require support for the clauses on which they
! depend; the fallback alone cannot establish correctness for such builds.
! The configure probe checks syntax acceptance, not execution behavior, and
! no portable probe can guarantee serial execution of every affected loop.
! Validate numerical results when changing compiler versions or loop
! parallelization options.
#ifndef HAVE_FC_DO_CONCURRENT_LOCALITY
#define HAVE_FC_DO_CONCURRENT_LOCALITY 1
#endif

#if HAVE_FC_DO_CONCURRENT_LOCALITY
#define DO_LOCALITY(X) X
#else
! Provide a statement before any trailing continuation character.
#define DO_LOCALITY(X) ; continue
#endif

#endif
