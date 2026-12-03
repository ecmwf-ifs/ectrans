! (C) Copyright 2008- ECMWF.
! (C) Copyright 2008- Meteo-France.
! 
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

SUBROUTINE GPNORM_TRANS(PGP, KFIELDS, KPROMA, PAVE, PMIN, PMAX, LDAVE_ONLY, KRESOL, &
  &                     LPGP_ON_GPU, PAVE_DP)


!**** *GPNORM_TRANS* - calculate grid-point norms

!     Purpose.
!     --------
!        calculate grid-point norms

!**   Interface.
!     ----------
!     CALL GPNORM_TRANS(...)

!     Explicit arguments :
!     --------------------
!     PGP(:,:,:) - gridpoint fields (input)
!                  PGP is  dimensioned (NPROMA,KFIELDS,NGPBLKS) where
!                  NPROMA is the blocking factor, KFIELDS the total number
!                  of fields and NGPBLKS the number of NPROMA blocks.
!     KFIELDS     - number of fields (input)
!                   (these do not have to be just levels)
!     KPROMA      - required blocking factor (input)
!     PAVE        - average (output)
!     PMIN        - minimum (input/output)
!     PMAX        - maximum (input/output)
!     LDAVE_ONLY  - T : PMIN and PMAX already contain local MIN and MAX
!     KRESOL      -  resolution tag (optional)
!                    default assumes first defined resolution
!     LPGP_ON_GPU -  unused on CPU; kept for interface compatibility
!     PAVE_DP     - average in DP (output)
!

!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 19th Sept 2008
!        R. El Khatib 07-08-2009 Optimisation directive for NEC
!        R. El Khatib 16-Sep-2019 merge with LAM code
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB, JPRD

!ifndef INTERFACE

USE TPM_DIM         ,ONLY : R
USE TPM_FIELDS      ,ONLY : F
USE SET_RESOL_MOD   ,ONLY : SET_RESOL
USE YOMHOOK         ,ONLY : LHOOK,   DR_HOOK,   JPHOOK
USE GPNORM_TRANS_CTL_MOD, ONLY : GPNORM_TRANS_CTL

!endif INTERFACE

IMPLICIT NONE

! Declaration of arguments
REAL(KIND=JPRB),    INTENT(IN)             :: PGP(:,:,:)
INTEGER(KIND=JPIM), INTENT(IN)             :: KFIELDS
INTEGER(KIND=JPIM), INTENT(IN)             :: KPROMA
REAL(KIND=JPRB),    INTENT(OUT)            :: PAVE(:)
REAL(KIND=JPRB),    INTENT(INOUT)          :: PMIN(:)
REAL(KIND=JPRB),    INTENT(INOUT)          :: PMAX(:)
LOGICAL,            INTENT(IN)             :: LDAVE_ONLY
INTEGER(KIND=JPIM), INTENT(IN),   OPTIONAL :: KRESOL
LOGICAL,            INTENT(IN),   OPTIONAL :: LPGP_ON_GPU
REAL(KIND=JPRD),    INTENT(OUT),  OPTIONAL :: PAVE_DP(:)

!ifndef INTERFACE

! Local variables
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPNORM_TRANS',0,ZHOOK_HANDLE)

! Set current resolution
CALL SET_RESOL(KRESOL)

IF (PRESENT(PAVE_DP)) THEN
  CALL GPNORM_TRANS_CTL(PGP, KFIELDS, KPROMA, PAVE, PMIN, PMAX, LDAVE_ONLY, F%RW, &
    &                   PAVE_DP=PAVE_DP)
ELSE
  CALL GPNORM_TRANS_CTL(PGP, KFIELDS, KPROMA, PAVE, PMIN, PMAX, LDAVE_ONLY, F%RW)
ENDIF

IF (LHOOK) CALL DR_HOOK('GPNORM_TRANS',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!endif INTERFACE


END SUBROUTINE GPNORM_TRANS
