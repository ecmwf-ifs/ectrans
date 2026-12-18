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

MODULE DIR_TRANS_VIEW_CTL_MOD
CONTAINS
SUBROUTINE DIR_TRANS_VIEW_CTL(KPROMA,KGPBLKS, &
                            & YDSPVVOR, YDSPVDIV, YDSPVSCALAR, &
                            & YDGVU,YDGVV,YDGVSCALAR)

!**** *DIR_TRANS_VIEW_CTL* - Control routine for direct spectral transform

!     Purpose.
!     --------
!        Control routine for the direct spectral transform operating on field views. The grid-point
!        fields are transposed to the latitudinal distribution (TRGTOL_VIEW), Fourier transformed
!        (FTDIR), transposed to the spectral-space distribution (TRLTOM) and then transformed to
!        spectral space with the direct Legendre transform (LTDIR_VIEW). The grid-point views cover
!        all fields, each tagged with the V-set that owns it, while the spectral views cover only
!        the fields owned by this V-set.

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

USE PARKIND_ECTRANS,                      ONLY: JPRBT, JPRD, JPIM
USE TPM_GEN,                              ONLY: NPROMATR
USE TPM_TRANS,                            ONLY: GROWING_ALLOCATION
USE BUFFERED_ALLOCATOR_MOD,               ONLY: BUFFERED_ALLOCATOR, MAKE_BUFFERED_ALLOCATOR, &
  &                                             INSTANTIATE_ALLOCATOR
USE FTDIR_MOD,                            ONLY: FTDIR_HANDLE, PREPARE_FTDIR, FTDIR
USE LTDIR_VIEW_MOD,                       ONLY: LTDIR_HANDLE, PREPARE_LTDIR, LTDIR_VIEW
USE TRGTOL_VIEW_MOD,                      ONLY: TRGTOL_HANDLE, PREPARE_TRGTOL, TRGTOL_VIEW
USE TRLTOM_MOD,                           ONLY: TRLTOM_HANDLE, PREPARE_TRLTOM, TRLTOM
USE TRLTOM_PACK_UNPACK,                   ONLY: TRLTOM_PACK_HANDLE, TRLTOM_UNPACK_HANDLE, &
  &                                             PREPARE_TRLTOM_PACK, PREPARE_TRLTOM_UNPACK, &
  &                                             TRLTOM_PACK, TRLTOM_UNPACK
USE ABORT_TRANS_MOD,                      ONLY: ABORT_TRANS
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW, GRID_VIEW
USE TPM_TRANS,                            ONLY: NPROMA, NGPBLKS
USE TPM_DISTR,                            ONLY: MYSETV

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

!New one
INTEGER(KIND=JPIM) :: IF_FS, IF_GP, IF_UV, IF_SCALAR, J
TYPE(GRID_VIEW),ALLOCATABLE :: YLGP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSET(:)

REAL(KIND=JPRBT), POINTER :: FOUBUF_IN(:), FOUBUF(:)
REAL(KIND=JPRBT), POINTER :: PREEL_REAL(:), PREEL_COMPLEX(:)

REAL(KIND=JPRBT), POINTER :: ZINPS(:), ZINPA(:)
REAL(KIND=JPRD), POINTER :: ZINPS0(:), ZINPA0(:)

TYPE(BUFFERED_ALLOCATOR) :: ALLOCATOR
TYPE(TRGTOL_HANDLE) :: HTRGTOL
TYPE(FTDIR_HANDLE) :: HFTDIR
TYPE(TRLTOM_PACK_HANDLE) :: HTRLTOM_PACK
TYPE(TRLTOM_HANDLE) :: HTRLTOM
TYPE(TRLTOM_UNPACK_HANDLE) :: HTRLTOM_UNPACK
TYPE(LTDIR_HANDLE) :: HLTDIR

! Perform transform
NPROMA = KPROMA
NGPBLKS = KGPBLKS

IF (NPROMATR > 0) THEN
  CALL ABORT_TRANS("NPROMATR > 0 not supported for GPU")
ENDIF

YLGP = [YDGVU, YDGVV, YDGVSCALAR]
IF_GP = SIZE(YLGP)
IF_UV = SIZE(YDSPVVOR)
IF_SCALAR = SIZE(YDSPVSCALAR)

ALLOCATE(IVSET(IF_GP))
IF_FS = 0
DO J = 1, IF_GP
  IF (YLGP(J)%IVSET == MYSETV) IF_FS = IF_FS + 1
  IVSET(J) = YLGP(J)%IVSET
ENDDO

! The local spectral views must match the grid-point fields assigned to this V-set
IF (IF_FS /= 2*IF_UV + IF_SCALAR .OR. SIZE(YDSPVDIV) /= IF_UV) THEN
  WRITE(0,*) 'DIR_TRANS_VIEW_CTL: MYSETV, IF_FS, SIZE(YDSPVVOR), SIZE(YDSPVDIV), SIZE(YDSPVSCALAR) &
    &= ', MYSETV, IF_FS, IF_UV, SIZE(YDSPVDIV), IF_SCALAR
  CALL ABORT_TRANS('DIR_TRANS_VIEW_CTL: local spectral and grid-point field counts are &
    &inconsistent')
ENDIF

! Prepare everything
ALLOCATOR = MAKE_BUFFERED_ALLOCATOR()
HTRGTOL = PREPARE_TRGTOL(ALLOCATOR,IF_GP,IF_FS)
IF (IF_FS > 0) THEN
  HFTDIR = PREPARE_FTDIR(ALLOCATOR,IF_FS)
  HTRLTOM_PACK = PREPARE_TRLTOM_PACK(ALLOCATOR, IF_FS)
  HTRLTOM = PREPARE_TRLTOM(ALLOCATOR, IF_FS)
  HTRLTOM_UNPACK = PREPARE_TRLTOM_UNPACK(ALLOCATOR, IF_FS)
  HLTDIR = PREPARE_LTDIR(ALLOCATOR, IF_FS, IF_UV)
ENDIF

CALL INSTANTIATE_ALLOCATOR(ALLOCATOR, GROWING_ALLOCATION)

! from the PGP arrays to PREEL_REAL
CALL GSTATS(158,0)
CALL TRGTOL_VIEW(ALLOCATOR, HTRGTOL, PREEL_REAL, IF_FS, IF_GP, KVSET = IVSET, YDGP = YLGP)

CALL GSTATS(158,1)

IF (IF_FS > 0) THEN
  ! Fourier transform from PREEL_REAL to PREEL_COMPLEX (in-place!)
  CALL GSTATS(106,0)
  CALL FTDIR(ALLOCATOR,HFTDIR,PREEL_REAL,PREEL_COMPLEX,IF_FS)
  CALL GSTATS(106,1)

  CALL GSTATS(153,0)

  CALL TRLTOM_PACK(ALLOCATOR,HTRLTOM_PACK,PREEL_COMPLEX,FOUBUF_IN,IF_FS)
  CALL TRLTOM(ALLOCATOR,HTRLTOM,FOUBUF_IN,FOUBUF,IF_FS)
  CALL TRLTOM_UNPACK(ALLOCATOR,HTRLTOM_UNPACK,FOUBUF,ZINPS,ZINPA,ZINPS0,ZINPA0,IF_FS,IF_UV)
  CALL GSTATS(153,1)

  CALL GSTATS(103,0)
  CALL LTDIR_VIEW(ALLOCATOR,HLTDIR,ZINPS,ZINPA,ZINPS0,ZINPA0,IF_FS,IF_UV,IF_SCALAR,YDSPVVOR,YDSPVDIV,YDSPVSCALAR)
  CALL GSTATS(103,1)
ENDIF

DEALLOCATE(IVSET)

END SUBROUTINE DIR_TRANS_VIEW_CTL
END MODULE DIR_TRANS_VIEW_CTL_MOD
