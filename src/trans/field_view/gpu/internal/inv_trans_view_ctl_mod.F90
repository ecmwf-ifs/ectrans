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
!        fields are transformed to Fourier space with the inverse Legendre transform (LTINV_VIEW),
!        transposed to the Fourier-space distribution (TRMTOL), processed in Fourier space (FSC),
!        inverse Fourier transformed (FTINV) and transposed to the grid-point views (TRLTOG_VIEW).
!        Which optional outputs are computed is determined by which grid-point view lists are
!        non-empty. The grid-point views cover all fields, each tagged with the V-set that owns it,
!        while the spectral views cover only the fields owned by this V-set.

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
!                           transposition (currently ignored)

!     ------------------------------------------------------------------

USE PARKIND_ECTRANS,                      ONLY: JPIM, JPRB, JPRBT, JPRD
USE TPM_GEN,                              ONLY: NPROMATR
USE TPM_DISTR,                            ONLY: MYSETV
USE TPM_TRANS,                            ONLY: LDIVGP, LSCDERS, LUVDER, LVORGP, &
  &                                             GROWING_ALLOCATION, NPROMA, NGPBLKS
USE ABORT_TRANS_MOD,                      ONLY: ABORT_TRANS
USE BUFFERED_ALLOCATOR_MOD,               ONLY: BUFFERED_ALLOCATOR, MAKE_BUFFERED_ALLOCATOR, &
  &                                             INSTANTIATE_ALLOCATOR
USE TRMTOL_MOD,                           ONLY: PREPARE_TRMTOL, TRMTOL_HANDLE, TRMTOL
USE LTINV_VIEW_MOD,                       ONLY: PREPARE_LTINV, LTINV_HANDLE, LTINV_VIEW
USE TRMTOL_PACK_UNPACK,                   ONLY: TRMTOL_PACK_HANDLE, TRMTOL_UNPACK_HANDLE, &
  &                                             PREPARE_TRMTOL_PACK, PREPARE_TRMTOL_UNPACK, &
  &                                             TRMTOL_PACK, TRMTOL_UNPACK
USE FSC_MOD,                              ONLY: FSC
USE FTINV_MOD,                            ONLY: FTINV_HANDLE, PREPARE_FTINV, FTINV
USE TRLTOG_VIEW_MOD,                      ONLY: TRLTOG_HANDLE, PREPARE_TRLTOG, TRLTOG_VIEW
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: SPEC_VIEW, GRID_VIEW

IMPLICIT NONE

#include "fspgl_intf.h"

INTEGER(KIND=JPIM),     INTENT(IN)                    :: KPROMA
INTEGER(KIND=JPIM),     INTENT(IN)                    :: KGPBLKS
TYPE(SPEC_VIEW),        INTENT(IN)                    :: YDSPVVOR(:)
TYPE(SPEC_VIEW),        INTENT(IN)                    :: YDSPVDIV(:)
TYPE(SPEC_VIEW),        INTENT(IN)                    :: YDSPVSCALAR(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVU(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVV(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVVOR(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVDIV(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVSCALAR(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVU_EW(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVV_EW(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVSCALAR_NS(:)
TYPE(GRID_VIEW),        INTENT(IN)                    :: YDGVSCALAR_EW(:)
PROCEDURE (FSPGL_INTF), INTENT(IN), POINTER, OPTIONAL :: FSPGL_PROC

! Local variables

REAL(KIND=JPRB), POINTER :: FOUBUF(:), FOUBUF_IN(:)
REAL(KIND=JPRBT), POINTER :: PREEL_REAL(:), PREEL_COMPLEX(:)
REAL(KIND=JPRBT), POINTER :: ZOUTS(:), ZOUTA(:)
REAL(KIND=JPRD), POINTER :: ZOUTS0(:), ZOUTA0(:)
INTEGER(KIND=JPIM) :: KUV_OFFSET, KSCALARS_OFFSET, KSCALARS_NSDER_OFFSET, &
    & KUV_EWDER_OFFSET, KSCALARS_EWDER_OFFSET
INTEGER(KIND=JPIM) :: IF_LEG, IF_FOURIER
INTEGER(KIND=JPIM) :: IFIRST
TYPE(GRID_VIEW),ALLOCATABLE :: YLGP(:)
INTEGER(KIND=JPIM) :: IF_UV,IF_UV_G,IF_SCALARS,IF_SCALARS_G,IF_FS,IF_GP,IF_OUT_LT
INTEGER(KIND=JPIM) :: IF_SCDERS,IF_SCDERS_G

TYPE(BUFFERED_ALLOCATOR) :: ALLOCATOR
TYPE(LTINV_HANDLE) :: HLTINV
TYPE(TRMTOL_PACK_HANDLE) :: HTRMTOL_PACK
TYPE(TRMTOL_HANDLE) :: HTRMTOL
TYPE(TRMTOL_UNPACK_HANDLE) :: HTRMTOL_UNPACK
TYPE(FTINV_HANDLE) :: HFTINV
TYPE(TRLTOG_HANDLE) :: HTRLTOG

INTEGER(KIND=JPIM) :: I,J
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSET(:)
!     ------------------------------------------------------------------

NPROMA = KPROMA
NGPBLKS = KGPBLKS

IF (NPROMATR > 0) THEN
  CALL ABORT_TRANS("NPROMATR > 0 not supported for GPU")
ENDIF

YLGP = [YDGVVOR,YDGVDIV,YDGVU,YDGVV,YDGVSCALAR,YDGVSCALAR_NS,YDGVU_EW,YDGVV_EW,YDGVSCALAR_EW]
IF_GP = SIZE(YLGP)

IF_UV_G = SIZE(YDGVU)
IF_SCALARS_G = SIZE(YDGVSCALAR)
IF_SCDERS_G = SIZE(YDGVSCALAR_NS)

! Compute Vertical domain decomposition
IF_UV = COUNT([ (YDGVU(J)%IVSET == MYSETV, J = 1, IF_UV_G) ])
IF_SCALARS = COUNT([ (YDGVSCALAR(J)%IVSET == MYSETV, J = 1, IF_SCALARS_G) ])
IF_SCDERS = COUNT([ (YDGVSCALAR_NS(J)%IVSET == MYSETV, J = 1, IF_SCDERS_G) ])

! The local spectral views must match the grid-point fields assigned to this V-set
IF (SIZE(YDSPVVOR) /= IF_UV .OR. SIZE(YDSPVDIV) /= IF_UV .OR. SIZE(YDSPVSCALAR) /= IF_SCALARS) THEN
  WRITE(0,*) 'INV_TRANS_VIEW_CTL: MYSETV, IF_UV, SIZE(YDSPVVOR), IF_SCALARS, SIZE(YDSPVSCALAR) = ', &
    & MYSETV, IF_UV, SIZE(YDSPVVOR), IF_SCALARS, SIZE(YDSPVSCALAR)
  CALL ABORT_TRANS('INV_TRANS_VIEW_CTL: local spectral and grid-point field counts are inconsistent')
ENDIF

! Initialize potentially unset offsets
KSCALARS_NSDER_OFFSET = -1
KUV_EWDER_OFFSET = -1
KSCALARS_EWDER_OFFSET = -1

IF_OUT_LT = 2*IF_UV + IF_SCALARS+IF_SCDERS

LVORGP = SIZE(YDGVVOR) > 0
LDIVGP = SIZE(YDGVDIV) > 0
LUVDER = SIZE(YDGVU_EW) > 0 .OR. SIZE(YDGVV_EW) > 0
LSCDERS = SIZE(YDGVSCALAR_NS) > 0 .OR. SIZE(YDGVSCALAR_EW) > 0

IF (IF_UV > 0 .AND. LVORGP) THEN
  IF_OUT_LT = IF_OUT_LT+IF_UV
ENDIF
IF (IF_UV > 0 .AND. LDIVGP) THEN
  IF_OUT_LT = IF_OUT_LT+IF_UV
ENDIF
IF_FS = IF_OUT_LT+IF_SCDERS
IF (IF_UV > 0 .AND. LUVDER) THEN
  IF_FS = IF_FS+2*IF_UV
ENDIF

! (note in ltinv we will initially start with a slightly different domain decomposition
! which always has vorticity and divergence because this is the actual input)
IFIRST = 0
IF (LVORGP) IFIRST = IFIRST + IF_UV ! Vorticity
IF (LDIVGP) IFIRST = IFIRST + IF_UV ! Divergence
KUV_OFFSET = IFIRST
IFIRST = IFIRST + IF_UV ! U
IFIRST = IFIRST + IF_UV ! V
KSCALARS_OFFSET = IFIRST
IFIRST = IFIRST + IF_SCALARS ! Scalars
IF (LSCDERS) THEN
  KSCALARS_NSDER_OFFSET = IFIRST
  IFIRST = IFIRST + IF_SCALARS ! Scalars NS Derivatives
ENDIF
! the rest of fields is being computed  in fourier space, namely in FSC
IF_LEG = IFIRST
IF (LUVDER) THEN
  KUV_EWDER_OFFSET = IFIRST
  IFIRST = IFIRST+2*IF_UV ! U and V derivatives
ENDIF
IF (LSCDERS) THEN
  KSCALARS_EWDER_OFFSET = IFIRST
  IFIRST = IFIRST + IF_SCALARS ! Scalars EW Derivatives
ENDIF
IF_FOURIER = IFIRST
IF (IF_FOURIER /= IF_FS) CALL ABORT_TRANS('Size mismatch: Wrong computation IF_FS')

ALLOCATOR = MAKE_BUFFERED_ALLOCATOR()
IF (IF_FS > 0) THEN
  HLTINV = PREPARE_LTINV(ALLOCATOR,IF_UV,IF_SCALARS,LVORGP,LDIVGP,LSCDERS)
  HTRMTOL_PACK = PREPARE_TRMTOL_PACK(ALLOCATOR,IF_LEG)
  HTRMTOL = PREPARE_TRMTOL(ALLOCATOR,IF_LEG)
  HTRMTOL_UNPACK = PREPARE_TRMTOL_UNPACK(ALLOCATOR,IF_FOURIER)
  HFTINV = PREPARE_FTINV(ALLOCATOR,IF_FOURIER)
ENDIF
HTRLTOG = PREPARE_TRLTOG(ALLOCATOR,IF_FOURIER,IF_GP)

CALL INSTANTIATE_ALLOCATOR(ALLOCATOR, GROWING_ALLOCATION)

IF (IF_FS > 0) THEN
  ! Legendre transformations
  CALL GSTATS(102,0)
  CALL LTINV_VIEW(ALLOCATOR,HLTINV,IF_UV,IF_SCALARS,&
      & YDSPVVOR, YDSPVDIV, YDSPVSCALAR,&
      & ZOUTS,ZOUTA,ZOUTS0,ZOUTA0)
  CALL GSTATS(102,1)

  ! Packing into send buffer, to fourier space and unpack
  CALL GSTATS(152,0)
  CALL TRMTOL_PACK(ALLOCATOR,HTRMTOL_PACK,ZOUTS,ZOUTA,ZOUTS0,ZOUTA0,FOUBUF_IN,IF_LEG)
  CALL TRMTOL(ALLOCATOR,HTRMTOL,FOUBUF_IN,FOUBUF,IF_LEG)
  CALL TRMTOL_UNPACK(ALLOCATOR,HTRMTOL_UNPACK,FOUBUF,PREEL_COMPLEX,IF_LEG,IF_FOURIER)
  CALL GSTATS(152,1)

  CALL GSTATS(107,0)
  ! compute NS derivatives
  CALL FSC(PREEL_COMPLEX, IF_FOURIER, IF_UV, IF_SCALARS, KUV_OFFSET, KSCALARS_OFFSET, &
      & KSCALARS_NSDER_OFFSET, KUV_EWDER_OFFSET, KSCALARS_EWDER_OFFSET)
  ! Legendre transformations
  CALL FTINV(ALLOCATOR, HFTINV, PREEL_COMPLEX,PREEL_REAL,IF_FOURIER)
  CALL GSTATS(107,1)
ENDIF

! Transposition into grid-point space
CALL GSTATS(157,0)

ALLOCATE(IVSET(IF_GP))
DO I=1,IF_GP
  IVSET(I) = YLGP(I)%IVSET
ENDDO

CALL TRLTOG_VIEW(ALLOCATOR,HTRLTOG,PREEL_REAL,IF_FOURIER,IF_GP,IVSET,YLGP)
DEALLOCATE(IVSET)
CALL GSTATS(157,1)

END SUBROUTINE INV_TRANS_VIEW_CTL
END MODULE INV_TRANS_VIEW_CTL_MOD
