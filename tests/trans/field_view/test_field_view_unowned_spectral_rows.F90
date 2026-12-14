! (C) Copyright 2026- ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.

! Inverse transform through the field-view API, with N-S/E-W derivatives, of two 2D (surface)
! scalar fields, each belonging to a different V-set (IVSET = [1] and [2]). Must be run on an even
! number of MPI tasks, which are split into two V-sets.
!
! As in the IFS (and ectrans-benchmark call mode 2), each 2D spectral field is allocated with one
! row on every task, but only the V-set named by its IVSET holds valid data. On the other V-set
! that row must not be touched by the transform; here it is filled with HUGE, so that any
! arithmetic on it raises an overflow, which is trapped. Previously, LS_COUNT/LS turned the
! unowned row into an extra SPEC_VIEW. LTINV_VIEW then fed it into SPNSDE together with the owned
! field (crashing there when it contained garbage), and the column layout of the Legendre output no
! longer matched the grid-point views (KF_OUT_LT is computed from the grid-point fields of the
! V-set), giving a wrong N-S derivative.
!
! Note that each V-set must own at least one field: otherwise KF_OUT_LT = 0 on that V-set and the
! Legendre transform (hence SPNSDE) is skipped there.
!
! The spectral data are constants (only the (m=0,n=0) coefficient is non-zero), so the expected
! grid-point fields are those constants and all derivatives are zero.

PROGRAM TEST_FIELD_VIEW_UNOWNED_SPECTRAL_ROWS

USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT32
USE, INTRINSIC :: IEEE_EXCEPTIONS, ONLY: IEEE_FLAG_TYPE, IEEE_OVERFLOW, IEEE_INVALID, &
  & IEEE_DIVIDE_BY_ZERO, IEEE_SUPPORT_HALTING, IEEE_SET_HALTING_MODE
USE PARKIND1, ONLY: JPIM, JPRB, JPRD
USE MPL_MODULE, ONLY: MPL_INIT, MPL_NPROC, MPL_ALLREDUCE, MPL_END
USE ECTRANS_FIELD_VIEW_MOD, ONLY: FIELD_VIEW, FIELD_VIEW_INIT, FIELD_VIEW_SET_DATA_PTR, &
  & FIELD_VIEW_SET_ACCESS, FIELD_VIEW_SET_NAME, FIELD_VIEW_SET_IVSET_PTR, FIELD_VIEW_INDEXING, &
  & FIELD_VIEW_ACCESS

IMPLICIT NONE

#include "setup_trans0.h"
#include "setup_trans.h"
#include "trans_inq.h"
#include "inv_trans_field_view.h"
#include "trans_end.h"

INTEGER(KIND=JPIM), PARAMETER :: JPTRUNCATION = 79
INTEGER(KIND=JPIM), PARAMETER :: JPNGDL = 2 * (JPTRUNCATION + 1)
INTEGER(KIND=JPIM), PARAMETER :: JPPROMA = 16
INTEGER(KIND=JPIM), PARAMETER :: JPNFLD = 2 ! One field per V-set
REAL(KIND=JPRB), PARAMETER :: PPTOLERANCE = 100.0_JPRB * EPSILON(1.0_JPRB)
REAL(KIND=JPRD), PARAMETER :: PPEARTH_RADIUS = 6371229.0_JPRD
REAL(KIND=JPRB), PARAMETER :: ZVALUE(JPNFLD) = [1.0_JPRB, 2.0_JPRB]

CHARACTER(LEN=32), TARGET :: CL_SPEC_NAME = "spectral scalar"
CHARACTER(LEN=32), TARGET :: CL_GRID_NAME = "grid scalar"
CHARACTER(LEN=32), TARGET :: CL_GRID_NS_NAME = "grid scalar NS"
CHARACTER(LEN=32), TARGET :: CL_GRID_EW_NAME = "grid scalar EW"

TYPE(FIELD_VIEW) :: YL_EMPTY(0)
TYPE(IEEE_FLAG_TYPE), PARAMETER :: YL_TRAPPED(3) = [IEEE_OVERFLOW, IEEE_INVALID, IEEE_DIVIDE_BY_ZERO]

REAL(KIND=JPRB), ALLOCATABLE, TARGET :: ZSP(:,:,:), ZGP(:,:,:), ZGP_NS(:,:,:), ZGP_EW(:,:,:)
INTEGER(KIND=C_INT), TARGET :: IVSET(JPNFLD)
INTEGER(KIND=JPIM) :: ILOEN(JPNGDL)
INTEGER(KIND=JPIM) :: IPROC, ISPEC2, IGPTOT, IGPBLKS, IMYSETV, IRET, JFLD, JLAT

! --------------------------------------------------------------------------------------------------
! Setup: two V-sets

CALL MPL_INIT
IPROC = MPL_NPROC()
IF (MOD(IPROC, 2) /= 0) THEN
  WRITE(0,*) 'This test needs an even number of MPI tasks (two V-sets), NPROC = ', IPROC
  ERROR STOP 1
ENDIF

CALL SETUP_TRANS0(KPRGPNS=IPROC, KPRGPEW=1, KPRTRW=IPROC/2, PRAD=PPEARTH_RADIUS)

DO JLAT = 1, JPTRUNCATION + 1
  ILOEN(JLAT) = 20 + 4 * JLAT
  ILOEN(JPNGDL - JLAT + 1) = ILOEN(JLAT)
END DO
CALL SETUP_TRANS(KSMAX=JPTRUNCATION, KDGL=JPNGDL, KLOEN=ILOEN)
CALL TRANS_INQ(KSPEC2=ISPEC2, KGPTOT=IGPTOT, KMYSETV=IMYSETV)
IGPBLKS = (IGPTOT - 1) / JPPROMA + 1

! --------------------------------------------------------------------------------------------------
! Spectral fields: field JFLD belongs to V-set JFLD. Both are allocated on every task, but outside
! their own V-set their contents are poison.

ALLOCATE(ZSP(1,ISPEC2,JPNFLD))
DO JFLD = 1, JPNFLD
  IVSET(JFLD) = INT(JFLD, C_INT)
  IF (JFLD == IMYSETV) THEN
    ZSP(:,:,JFLD) = 0.0_JPRB
    IF (HAVE_M0_MODE()) ZSP(1,1,JFLD) = ZVALUE(JFLD)
  ELSE
    ZSP(:,:,JFLD) = HUGE(1.0_JPRB)
  ENDIF
ENDDO

ALLOCATE(ZGP(JPPROMA,IGPBLKS,JPNFLD), ZGP_NS(JPPROMA,IGPBLKS,JPNFLD), ZGP_EW(JPPROMA,IGPBLKS,JPNFLD))

! --------------------------------------------------------------------------------------------------
! Inverse transform, with floating-point exceptions trapped

CALL SET_HALTING(.TRUE.)

#ifdef ACCGPU
!$ACC DATA COPYIN(ZSP) COPYOUT(ZGP,ZGP_NS,ZGP_EW)
#endif
#ifdef OMPGPU
!$OMP TARGET DATA MAP(TO:ZSP) MAP(FROM:ZGP,ZGP_NS,ZGP_EW)
#endif
CALL INV_TRANS_FIELD_VIEW( &
  & KRESOL=1_INT32, &
  & YDSPSCALAR=[(MAKE_FIELD_VIEW(ZSP(:,:,JFLD), FIELD_VIEW_INDEXING%LEVEL_SPEC2, CL_SPEC_NAME, &
  &                              .TRUE., IVSET(JFLD:JFLD)), JFLD = 1, JPNFLD)], &
  & YDSPVOR=YL_EMPTY, &
  & YDSPDIV=YL_EMPTY, &
  & YDGPSCALAR=[(MAKE_FIELD_VIEW(ZGP(:,:,JFLD), FIELD_VIEW_INDEXING%NPROMA_BLOCK, CL_GRID_NAME, &
  &                              .FALSE.), JFLD = 1, JPNFLD)], &
  & YDGPU=YL_EMPTY, &
  & YDGPV=YL_EMPTY, &
  & YDGPVOR=YL_EMPTY, &
  & YDGPDIV=YL_EMPTY, &
  & YDGPSCALAR_NS=[(MAKE_FIELD_VIEW(ZGP_NS(:,:,JFLD), FIELD_VIEW_INDEXING%NPROMA_BLOCK, CL_GRID_NS_NAME, &
  &                                 .FALSE.), JFLD = 1, JPNFLD)], &
  & YDGPSCALAR_EW=[(MAKE_FIELD_VIEW(ZGP_EW(:,:,JFLD), FIELD_VIEW_INDEXING%NPROMA_BLOCK, CL_GRID_EW_NAME, &
  &                                 .FALSE.), JFLD = 1, JPNFLD)], &
  & YDGPU_EW=YL_EMPTY, &
  & YDGPV_EW=YL_EMPTY)
#ifdef ACCGPU
!$ACC END DATA
#endif
#ifdef OMPGPU
!$OMP END TARGET DATA
#endif

CALL SET_HALTING(.FALSE.)

! --------------------------------------------------------------------------------------------------
! Check results

IRET = 0
DO JFLD = 1, JPNFLD
  IF (.NOT. GP_EQ(ZGP(:,:,JFLD), ZVALUE(JFLD))) THEN
    WRITE(0,*) 'Wrong grid-point value for field ', JFLD
    IRET = 1
  ENDIF
  IF (.NOT. GP_EQ(ZGP_NS(:,:,JFLD), 0.0_JPRB)) THEN
    WRITE(0,*) 'Wrong N-S derivative for field ', JFLD
    IRET = 1
  ENDIF
  IF (.NOT. GP_EQ(ZGP_EW(:,:,JFLD), 0.0_JPRB)) THEN
    WRITE(0,*) 'Wrong E-W derivative for field ', JFLD
    IRET = 1
  ENDIF
ENDDO

CALL MPL_ALLREDUCE(IRET, CDOPER="MAX")

DEALLOCATE(ZGP_EW, ZGP_NS, ZGP, ZSP)
CALL TRANS_END
CALL MPL_END(LDMEMINFO=.FALSE.)

IF (IRET /= 0) ERROR STOP 1

CONTAINS

! Enable or disable halting on overflow, invalid operation and division by zero
SUBROUTINE SET_HALTING(LDHALT)
  LOGICAL, INTENT(IN) :: LDHALT
  INTEGER :: J

  DO J = 1, SIZE(YL_TRAPPED)
    IF (IEEE_SUPPORT_HALTING(YL_TRAPPED(J))) CALL IEEE_SET_HALTING_MODE(YL_TRAPPED(J), LDHALT)
  ENDDO
END SUBROUTINE SET_HALTING

LOGICAL FUNCTION HAVE_M0_MODE()
  INTEGER(KIND=JPIM) :: INUMP
  INTEGER(KIND=JPIM), ALLOCATABLE :: IMYMS(:)

  CALL TRANS_INQ(KNUMP=INUMP)
  ALLOCATE(IMYMS(INUMP))
  CALL TRANS_INQ(KMYMS=IMYMS)
  HAVE_M0_MODE = ANY(IMYMS == 0)
END FUNCTION HAVE_M0_MODE

! Check that the first IGPTOT points of a (NPROMA, NBLKS) grid-point field all equal PVAL
! (written so that NaN never compares equal)
LOGICAL FUNCTION GP_EQ(PGP, PVAL)
  REAL(KIND=JPRB), INTENT(IN) :: PGP(:,:)
  REAL(KIND=JPRB), INTENT(IN) :: PVAL
  INTEGER(KIND=JPIM) :: JBLK, IEND

  GP_EQ = .TRUE.
  DO JBLK = 1, SIZE(PGP, 2)
    IEND = MIN(JPPROMA, IGPTOT - (JBLK - 1) * JPPROMA)
    GP_EQ = GP_EQ .AND. ALL(ABS(PGP(1:IEND,JBLK) - PVAL) < PPTOLERANCE)
  ENDDO
END FUNCTION GP_EQ

FUNCTION MAKE_FIELD_VIEW(PDATA, KINDEXING, CDNAME, LDREADONLY, KVSET) RESULT(YLFV)
  REAL(KIND=JPRB), TARGET, INTENT(INOUT) :: PDATA(:,:)
  INTEGER, INTENT(IN) :: KINDEXING
  CHARACTER(LEN=*), TARGET, INTENT(IN) :: CDNAME
  LOGICAL, INTENT(IN) :: LDREADONLY
  INTEGER(KIND=C_INT), TARGET, OPTIONAL, INTENT(IN) :: KVSET(:)
  TYPE(FIELD_VIEW) :: YLFV
  REAL(KIND=JPRB), POINTER :: ZPTR(:,:)
  INTEGER :: ILOCATION

#if defined(ACCGPU) || defined(OMPGPU)
  ILOCATION = FIELD_VIEW_ACCESS%DEVICE
#else
  ILOCATION = FIELD_VIEW_ACCESS%HOST
#endif

  CALL FIELD_VIEW_INIT(YLFV)
  ZPTR => PDATA
  CALL FIELD_VIEW_SET_DATA_PTR(YLFV, ZPTR)
  YLFV%INDEXING = KINDEXING
  CALL FIELD_VIEW_SET_NAME(YLFV, CDNAME)
  IF (LDREADONLY) THEN
    CALL FIELD_VIEW_SET_ACCESS(YLFV, ILOCATION, FIELD_VIEW_ACCESS%READONLY)
  ELSE
    CALL FIELD_VIEW_SET_ACCESS(YLFV, ILOCATION)
  ENDIF
  IF (PRESENT(KVSET)) CALL FIELD_VIEW_SET_IVSET_PTR(YLFV, KVSET)
END FUNCTION MAKE_FIELD_VIEW

END PROGRAM TEST_FIELD_VIEW_UNOWNED_SPECTRAL_ROWS
