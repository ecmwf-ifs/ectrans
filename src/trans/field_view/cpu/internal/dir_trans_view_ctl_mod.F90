! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE DIR_TRANS_VIEW_CTL_MOD
CONTAINS
SUBROUTINE DIR_TRANS_VIEW_CTL(KPROMA,KGPBLKS, &
                            & YDSPVVOR, YDSPVDIV, YDSPVSCALAR, &
                            & YDGVU,YDGVV,YDGVSCALAR)

!**** *DIR_TRANS_VIEW_CTL* - Control routine for direct spectral transform

!     Purpose.
!     --------
!        Control routine for the direct spectral transform operating on field views. The grid-point
!        fields are transformed to Fourier space (FTDIR_VIEW_CTL) and then to spectral space with
!        the direct Legendre transform (LTDIR_VIEW_CTL). The grid-point views cover all fields, each
!        tagged with the V-set that owns it, while the spectral views cover only the fields owned by
!        this V-set.

!     Explicit arguments :
!     --------------------
!        KPROMA         - number of grid points per block (NPROMA)
!        KGPBLKS        - number of grid-point blocks
!        YDSPVVOR(:)    - views of local spectral vorticity fields (output)
!        YDSPVDIV(:)    - views of local spectral divergence fields (output)
!        YDSPVSCALAR(:) - views of local spectral scalar fields (output)
!        YDGVU(:)       - views of grid-point u-wind fields (input)
!        YDGVV(:)       - views of grid-point v-wind fields (input)
!        YDGVSCALAR(:)  - views of grid-point scalar fields (input)

!     ------------------------------------------------------------------

USE PARKIND1,                             ONLY: JPIM
USE TPM_GEN,                              ONLY: NPROMATR
USE LTDIR_VIEW_CTL_MOD,                   ONLY: LTDIR_VIEW_CTL
USE FTDIR_VIEW_CTL_MOD,                   ONLY: FTDIR_VIEW_CTL
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW, GRID_VIEW
USE TPM_TRANS,                            ONLY: NPROMA, NGPBLKS
USE TPM_DISTR,                            ONLY: MYSETV
USE ABORT_TRANS_MOD,                      ONLY: ABORT_TRANS

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA
INTEGER(KIND=JPIM), INTENT(IN) :: KGPBLKS
TYPE(SPEC_VIEW),    INTENT(IN) :: YDSPVVOR(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDSPVDIV(:)
TYPE(SPEC_VIEW),    INTENT(IN) :: YDSPVSCALAR(:)
TYPE(GRID_VIEW),    INTENT(IN) :: YDGVU(:)
TYPE(GRID_VIEW),    INTENT(IN) :: YDGVV(:)
TYPE(GRID_VIEW),    INTENT(IN) :: YDGVSCALAR(:)

! Local variables

INTEGER(KIND=JPIM) :: IF_FS, IF_GP, J
TYPE(GRID_VIEW),ALLOCATABLE :: YLGP(:)
!     ------------------------------------------------------------------

! Perform transform
NPROMA = KPROMA
NGPBLKS = KGPBLKS

IF (NPROMATR > 0) THEN
  CALL ABORT_TRANS('DIR_TRANS_VIEW_CTL NPROMATR not implemented')
ELSE
  YLGP = [YDGVU, YDGVV, YDGVSCALAR]
  IF_GP = SIZE(YLGP)
  IF_FS = COUNT([ (YLGP(J)%IVSET == MYSETV, J = 1, IF_GP) ])

  ! The local spectral views must match the grid-point fields assigned to this V-set
  IF (IF_FS /= 2*SIZE(YDSPVVOR) + SIZE(YDSPVSCALAR) .OR. SIZE(YDSPVVOR) /= SIZE(YDSPVDIV)) THEN
    WRITE(0,*) 'DIR_TRANS_VIEW_CTL: MYSETV, IF_FS, SIZE(YDSPVVOR), SIZE(YDSPVDIV), &
      &SIZE(YDSPVSCALAR) = ', MYSETV, IF_FS, SIZE(YDSPVVOR), SIZE(YDSPVDIV), SIZE(YDSPVSCALAR)
    CALL ABORT_TRANS('DIR_TRANS_VIEW_CTL: local spectral and grid-point field counts are &
      &inconsistent')
  ENDIF

  CALL FTDIR_VIEW_CTL(IF_GP, IF_FS, YDGP=YLGP)

  CALL LTDIR_VIEW_CTL(IF_FS, YDSPVVOR=YDSPVVOR, YDSPVDIV=YDSPVDIV, YDSPVSCALAR=YDSPVSCALAR)
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE DIR_TRANS_VIEW_CTL
END MODULE DIR_TRANS_VIEW_CTL_MOD
