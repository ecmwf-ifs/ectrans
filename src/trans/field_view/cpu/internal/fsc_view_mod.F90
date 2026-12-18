! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE FSC_VIEW_MOD
CONTAINS
SUBROUTINE FSC_VIEW(KGL,&
 & YDPUV,YDPSCALAR,&
 & YDPUV_EW,YDPSCALAR_NS,YDPSCALAR_EW)

!**** *FSC_VIEW* - Division by a*cos(theta), east-west derivatives

!     Purpose.
!     --------
!        For one latitude in Fourier space, divide u, v and the N-S derivatives of scalars by
!        a*cos(theta), and compute the E-W derivatives of u and v (if LUVDER) and of the scalars (if
!        scalar N-S derivatives are present). For shifted lat-lon output grids, a phase shift is
!        first applied to all fields.

!     Explicit arguments :
!     --------------------
!        KGL             - local latitude index in Fourier space
!        YDPUV(:)        - views of Fourier u-wind then v-wind fields (input/output)
!        YDPSCALAR(:)    - views of Fourier scalar fields (input/output)
!        YDPUV_EW(:)     - views of Fourier E-W derivatives of u then v (output)
!        YDPSCALAR_NS(:) - views of Fourier N-S derivatives of scalars (input/output)
!        YDPSCALAR_EW(:) - views of Fourier E-W derivatives of scalars (output)

!     ------------------------------------------------------------------

USE PARKIND1,                             ONLY: JPIM, JPRB
USE TPM_TRANS,                            ONLY: LUVDER, LATLON
USE TPM_DISTR,                            ONLY: D, MYSETW
USE TPM_FIELDS,                           ONLY: F
USE TPM_GEOMETRY,                         ONLY: G
USE TPM_FLT,                              ONLY: S
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KGL
TYPE(SPEC_VIEW),    INTENT(IN) :: YDPUV(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDPSCALAR(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDPUV_EW(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDPSCALAR_NS(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDPSCALAR_EW(:)

REAL(KIND=JPRB) :: ZACHTE, ZMUL, ZACHTE2, ZSHIFT, ZPI
REAL(KIND=JPRB) :: ZAMP, ZPHASE
INTEGER(KIND=JPIM) :: IMEN, ISTAGTF
REAL(KIND=JPRB), POINTER :: ZZ(:),ZZD(:)

INTEGER(KIND=JPIM) :: JLON,JF,IGLG,II,IR,JM
INTEGER(KIND=JPIM) :: KF_UV,KF_SCALARS,KF_SCDERS

KF_UV = SIZE(YDPUV)/2
KF_SCALARS = SIZE(YDPSCALAR)
KF_SCDERS = SIZE(YDPSCALAR_NS)

!------------------------------------------------------------------

IGLG    = D%NPTRLS(MYSETW)+KGL-1
ZACHTE  = REAL(F%RACTHE(IGLG),JPRB)
IMEN    = G%NMEN(IGLG)
ISTAGTF = D%NSTAGTF(KGL)
ZACHTE2 = REAL(F%RACTHE(IGLG),JPRB)

IF( LATLON.AND.S%LDLL ) THEN
  ZPI = 2.0_JPRB*ASIN(1.0_JPRB)
  ZACHTE2 = 1._JPRB
  ZACHTE  = REAL(F%RACTHE2(IGLG),JPRB)

  ! apply shift for (even) lat-lon output grid
  IF( S%LSHIFTLL ) THEN
    ZSHIFT = ZPI/REAL(G%NLOEN(IGLG),JPRB)

    DO JF=1,KF_SCALARS
      ZZ=>YDPSCALAR(JF)%P
      DO JM=0,IMEN
        IR = ISTAGTF+2*JM+1
        II = IR+1

        ! calculate amplitude and add phase shift then reconstruct A,B
        ZAMP = SQRT(ZZ(IR)**2 + ZZ(II)**2)
        ZPHASE = ATAN2(ZZ(II),ZZ(IR)) + REAL(JM,JPRB)*ZSHIFT

        ZZ(IR) = ZAMP*COS(ZPHASE)
        ZZ(II) = ZAMP*SIN(ZPHASE)
      ENDDO
    ENDDO
    IF(KF_SCDERS > 0)THEN
      DO JF=1,KF_SCALARS
        ZZ=>YDPSCALAR_NS(JF)%P
        DO JM=0,IMEN
          IR = ISTAGTF+2*JM+1
          II = IR+1
          ! calculate amplitude and phase shift and reconstruct A,B
          ZAMP = SQRT(ZZ(IR)**2 + ZZ(II)**2)
          ZPHASE = ATAN2(ZZ(II),ZZ(IR)) + REAL(JM,JPRB)*ZSHIFT
          ZZ(IR) = ZAMP*COS(ZPHASE)
          ZZ(II) = ZAMP*SIN(ZPHASE)
        ENDDO
      ENDDO
    ENDIF
    DO JF=1,2*KF_UV
      ZZ=>YDPUV(JF)%P
      DO JM=0,IMEN
        IR = ISTAGTF+2*JM+1
        II = IR+1
        ! calculate amplitude and phase shift and reconstruct A,B
        ZAMP = SQRT(ZZ(IR)**2 + ZZ(II)**2)
        ZPHASE = ATAN2(ZZ(II),ZZ(IR)) + REAL(JM,JPRB)*ZSHIFT
        ZZ(IR) =  ZAMP*COS(ZPHASE)
        ZZ(II) =  ZAMP*SIN(ZPHASE)
      ENDDO
    ENDDO
  ENDIF
ENDIF

  !     ------------------------------------------------------------------

!*       1.    DIVIDE U V AND N-S DERIVATIVES BY A*COS(THETA)
!              ----------------------------------------------

!*       1.1      U AND V.

IF(KF_UV > 0) THEN
  DO JF=1,2*KF_UV
    ZZ=>YDPUV(JF)%P
    DO JLON=ISTAGTF+1,ISTAGTF+2*(IMEN+1)
      ZZ(JLON) =ZZ(JLON)*ZACHTE2
    ENDDO
  ENDDO
ENDIF

!*      1.2      N-S DERIVATIVES

IF(KF_SCDERS > 0)THEN
  DO JF=1,KF_SCALARS
    ZZ=>YDPSCALAR_NS(JF)%P
    DO JLON=ISTAGTF+1,ISTAGTF+2*(IMEN+1)
      ZZ(JLON) = ZZ(JLON)*ZACHTE2
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    EAST-WEST DERIVATIVES
!              ---------------------

!*       2.1      U AND V.

IF(LUVDER)THEN
  DO JF=1,2*KF_UV
    ZZ=>YDPUV(JF)%P
    ZZD=>YDPUV_EW(JF)%P
    DO JM=0,IMEN
      IR = ISTAGTF+2*JM+1
      II = IR+1
      ZMUL = ZACHTE*JM
      ZZD(IR) = -ZZ(II)*ZMUL
      ZZD(II) =  ZZ(IR)*ZMUL
    ENDDO
  ENDDO
ENDIF

!*       2.2     SCALAR VARIABLES

IF(KF_SCDERS > 0)THEN
  DO JF=1,KF_SCALARS
    ZZ=>YDPSCALAR(JF)%P
    ZZD=>YDPSCALAR_EW(JF)%P
    DO JM=0,IMEN
      IR = ISTAGTF+2*JM+1
      II = IR+1
      ZMUL = ZACHTE*JM
      ZZD(IR) = -ZZ(II)*ZMUL
      ZZD(II) =  ZZ(IR)*ZMUL
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE FSC_VIEW
END MODULE FSC_VIEW_MOD
