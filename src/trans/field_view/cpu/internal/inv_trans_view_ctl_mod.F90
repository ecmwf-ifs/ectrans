! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE INV_TRANS_VIEW_CTL_MOD
CONTAINS
SUBROUTINE INV_TRANS_VIEW_CTL(KPROMA,KGPBLKS, &
                            & YDSPVVOR, YDSPVDIV, YDSPVSCALAR, &
                            & YDGVU,YDGVV,&
                            & YDGVVOR,YDGVDIV,&
                            & YDGVSCALAR,&
                            & YDGVU_EW,YDGVV_EW,&
                            & YDGVSCALAR_NS, YDGVSCALAR_EW,&
                            & FSPGL_PROC)

!**** *INV_TRANS_VIEW_CTL* - Control routine for inverse spectral transform

!     Purpose.
!     --------
!        Control routine for the inverse spectral transform operating on field views. The spectral
!        fields are transformed to Fourier space with the inverse Legendre transform
!        (LTINV_VIEW_CTL) and then to grid-point space (FTINV_VIEW_CTL). Which optional outputs are
!        computed is determined by which grid-point view lists are non-empty. The grid-point views
!        cover all fields, each tagged with the V-set that owns it, while the spectral views cover
!        only the fields owned by this V-set.

!     Explicit arguments :
!     --------------------
!        KPROMA           - number of grid points per block (NPROMA)
!        KGPBLKS          - number of grid-point blocks
!        YDSPVVOR(:)      - views of local spectral vorticity fields (input)
!        YDSPVDIV(:)      - views of local spectral divergence fields (input)
!        YDSPVSCALAR(:)   - views of local spectral scalar fields (input)
!        YDGVU(:)         - views of grid-point u-wind fields (output)
!        YDGVV(:)         - views of grid-point v-wind fields (output)
!        YDGVVOR(:)       - views of grid-point vorticity fields (output, may be empty)
!        YDGVDIV(:)       - views of grid-point divergence fields (output, may be empty)
!        YDGVSCALAR(:)    - views of grid-point scalar fields (output)
!        YDGVU_EW(:)      - views of grid-point E-W derivatives of u (output, may be empty)
!        YDGVV_EW(:)      - views of grid-point E-W derivatives of v (output, may be empty)
!        YDGVSCALAR_NS(:) - views of grid-point N-S derivatives of scalars (output, may be empty)
!        YDGVSCALAR_EW(:) - views of grid-point E-W derivatives of scalars (output, may be empty)
!        FSPGL_PROC       - optional external procedure to be executed in Fourier space before
!                           transposition

!     ------------------------------------------------------------------

USE PARKIND1,                             ONLY: JPIM
USE TPM_GEN,                              ONLY: NPROMATR
USE TPM_TRANS,                            ONLY: LDIVGP, LSCDERS, LUVDER, LVORGP, NPROMA, NGPBLKS
USE TPM_DISTR,                            ONLY: MYSETV
USE LTINV_VIEW_CTL_MOD,                   ONLY: LTINV_VIEW_CTL
USE FTINV_VIEW_CTL_MOD,                   ONLY: FTINV_VIEW_CTL
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW, GRID_VIEW
USE ABORT_TRANS_MOD,                      ONLY: ABORT_TRANS

IMPLICIT NONE

#include "fspgl_intf.h"

INTEGER(KIND=JPIM),    INTENT(IN)                    :: KPROMA
INTEGER(KIND=JPIM),    INTENT(IN)                    :: KGPBLKS
TYPE(SPEC_VIEW),       INTENT(IN)                    :: YDSPVVOR(:)
TYPE(SPEC_VIEW),       INTENT(IN)                    :: YDSPVDIV(:)
TYPE(SPEC_VIEW),       INTENT(IN)                    :: YDSPVSCALAR(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVU(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVV(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVVOR(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVDIV(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVSCALAR(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVU_EW(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVV_EW(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVSCALAR_NS(:)
TYPE(GRID_VIEW),       INTENT(IN)                    :: YDGVSCALAR_EW(:)
PROCEDURE(FSPGL_INTF), INTENT(IN), POINTER, OPTIONAL :: FSPGL_PROC

INTEGER(KIND=JPIM) :: IF_UV,IF_UV_G,IF_SCALARS,IF_SCALARS_G,IF_FS,IF_GP,IF_OUT_LT
INTEGER(KIND=JPIM) :: IF_SCDERS,IF_SCDERS_G
INTEGER(KIND=JPIM) :: J

NPROMA = KPROMA
NGPBLKS = KGPBLKS

IF_UV_G = SIZE(YDGVU)
IF_SCALARS_G = SIZE(YDGVSCALAR)
IF_SCDERS_G = SIZE(YDGVSCALAR_NS)

IF_UV = COUNT([ (YDGVU(J)%IVSET == MYSETV, J = 1, IF_UV_G) ])
IF_SCALARS = COUNT([ (YDGVSCALAR(J)%IVSET == MYSETV, J = 1, IF_SCALARS_G) ])
IF_SCDERS = COUNT([ (YDGVSCALAR_NS(J)%IVSET == MYSETV, J = 1, IF_SCDERS_G) ])

! The local spectral views must match the grid-point fields assigned to this V-set
IF (SIZE(YDSPVVOR) /= IF_UV .OR. SIZE(YDSPVDIV) /= IF_UV .OR. SIZE(YDSPVSCALAR) /= IF_SCALARS) THEN
  WRITE(0,*) 'INV_TRANS_VIEW_CTL: MYSETV, IF_UV, SIZE(YDSPVVOR), IF_SCALARS, SIZE(YDSPVSCALAR) = ', &
    & MYSETV, IF_UV, SIZE(YDSPVVOR), IF_SCALARS, SIZE(YDSPVSCALAR)
  CALL ABORT_TRANS('INV_TRANS_VIEW_CTL: local spectral and grid-point field counts are &
    &inconsistent')
ENDIF

LVORGP = SIZE(YDGVVOR) > 0
LDIVGP = SIZE(YDGVDIV) > 0
LUVDER = SIZE(YDGVU_EW) > 0 .OR. SIZE(YDGVV_EW) > 0
LSCDERS = SIZE(YDGVSCALAR_NS) > 0 .OR. SIZE(YDGVSCALAR_EW) > 0

IF_GP = SIZE(YDGVU) + SIZE(YDGVV) + SIZE(YDGVSCALAR) + SIZE(YDGVVOR) + SIZE(YDGVDIV) +&
        &SIZE(YDGVU_EW) + SIZE(YDGVV_EW) + SIZE(YDGVSCALAR_NS) + SIZE(YDGVSCALAR_EW)

! Local number of fields coming out from inverse LT (per V-set)
IF_OUT_LT = 2 * IF_UV + IF_SCALARS + IF_SCDERS

IF (IF_UV > 0 .AND. LVORGP) THEN
  IF_OUT_LT = IF_OUT_LT + IF_UV
ENDIF
IF (IF_UV > 0 .AND. LDIVGP) THEN
  IF_OUT_LT = IF_OUT_LT + IF_UV
ENDIF
IF_FS = IF_OUT_LT + IF_SCDERS
IF (IF_UV > 0 .AND. LUVDER) THEN
  IF_FS = IF_FS + 2 * IF_UV
ENDIF

!     ------------------------------------------------------------------

! Perform transform
IF(NPROMATR > 0) THEN
  CALL ABORT_TRANS('INV_TRANS_VIEW NPROMATR not implemented')
ELSE
  CALL LTINV_VIEW_CTL(IF_OUT_LT,&
   &YDSPVVOR=YDSPVVOR,YDSPVDIV=YDSPVDIV,YDSPVSCALAR=YDSPVSCALAR,&
   &FSPGL_PROC=FSPGL_PROC)

  CALL FTINV_VIEW_CTL(IF_GP, IF_FS, IF_OUT_LT, &
   & YDGVU=YDGVU,YDGVV=YDGVV,YDGVSCALAR=YDGVSCALAR,&
   & YDGVVOR=YDGVVOR,YDGVDIV=YDGVDIV,&
   & YDGVU_EW=YDGVU_EW,YDGVV_EW=YDGVV_EW, &
   & YDGVSCALAR_NS=YDGVSCALAR_NS,YDGVSCALAR_EW=YDGVSCALAR_EW)
ENDIF

!     ------------------------------------------------------------------
END SUBROUTINE INV_TRANS_VIEW_CTL
END MODULE INV_TRANS_VIEW_CTL_MOD
