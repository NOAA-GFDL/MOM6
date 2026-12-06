#ifndef LEGACY_IFORT_COMPAT_H_
#define LEGACY_IFORT_COMPAT_H_

#if defined(__INTEL_COMPILER) && !defined(__INTEL_LLVM_COMPILER)
#define IFORT_ONLY(statement) statement
#else
#define IFORT_ONLY(statement)
#endif

! Used after a leading ! to emit a directive only for legacy remnant rounding.
#ifdef MOM6_LEGACY_REMNANT_ROUNDING
#define LEGACY_IFORT(directive) IFORT_ONLY(directive)
#else
#define LEGACY_IFORT(directive)
#endif

#endif
