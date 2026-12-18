! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
! (C) Copyright 2022- NVIDIA.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE UPDSP_VIEW_MOD
CONTAINS
SUBROUTINE UPDSP_VIEW(KF_UV,KF_SCALARS,POA1, YDSPVSCALAR)

!**** *UPDSP_VIEW* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        Update the spectral scalar views for all local zonal wavenumbers from POA1. Vorticity and
!        divergence are updated directly in LTDIR_VIEW.

!     Explicit arguments :
!     --------------------
!        KF_UV          - local number of u-v fields (u and v come before the scalars in POA1)
!        KF_SCALARS     - local number of scalar fields
!        POA1(:,:,:)    - output of the direct Legendre transform, dimensioned (2 * field, total
!                         wavenumber, local zonal wavenumber) (input)
!        YDSPVSCALAR(:) - views of local spectral scalar fields (output)

!     ------------------------------------------------------------------

USE PARKIND_ECTRANS,                      ONLY: JPIM, JPRBT
USE UPDSPB_VIEW_MOD,                      ONLY: UPDSPB_VIEW
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KF_UV
INTEGER(KIND=JPIM), INTENT(IN) :: KF_SCALARS
REAL(KIND=JPRBT),   INTENT(IN) :: POA1(:,:,:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDSPVSCALAR(:)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IST, IEND

!     ------------------------------------------------------------------

!*       1.    UPDATE FIELDS
!              -------------

!*       1.1      VORTICITY AND DIVERGENCE.
IST = 1
IST = IST+4*KF_UV

!*       1.2   SCALARS

IF (KF_SCALARS > 0) THEN
  IEND = IST+2*KF_SCALARS-1
  CALL UPDSPB_VIEW(POA1(IST:IEND,:,:),YDSPVSCALAR)
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE UPDSP_VIEW
END MODULE UPDSP_VIEW_MOD
