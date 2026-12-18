! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE TRLTOG_VIEW_MOD


USE PARKIND1,                             ONLY: JPIM, JPRB
USE YOMHOOK,                              ONLY: LHOOK, DR_HOOK, JPHOOK
USE TPM_DISTR,                            ONLY: D
USE TRGL_MOD,                             ONLY: TRGL_BUFFERS
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: GRID_VIEW

IMPLICIT NONE

PUBLIC TRLTOG_VIEW
PRIVATE TRLTOG_VIEW_COMM

CONTAINS

SUBROUTINE TRLTOG_VIEW(PGLAT, KF_FS, KF_GP, KVSET, YDGP)

!**** *TRLTOG_VIEW* - Transposition from latitudinal to grid-point structure

!     Purpose.
!     --------
!        Head routine for the transposition of grid-point data from latitudinal structure to column
!        structure, between the inverse Fourier transform and grid-point calculations. This is the
!        inverse of TRGTOL_VIEW. Sets up the transposition buffers and calls TRLTOG_VIEW_COMM.

!     Explicit arguments :
!     --------------------
!        PGLAT    - latitudinal data after inverse FFT (input)
!        KF_FS    - number of fields in Fourier space
!        KF_GP    - total number of grid-point fields
!        KVSET(:) - V-set for each grid-point field
!        YDGP(:)  - views of blocked grid-point fields (output)

!     ------------------------------------------------------------------

USE TRGL_MOD, ONLY: ALLOCATE_BUFFERS_CST, TRGL_PROLOG, ALLOCATE_BUFFERS_SR

IMPLICIT NONE

REAL(KIND=JPRB),    INTENT(INOUT) :: PGLAT(KF_FS,D%NLENGTF)
INTEGER(KIND=JPIM), INTENT(IN)    :: KF_FS
INTEGER(KIND=JPIM), INTENT(IN)    :: KF_GP
INTEGER(KIND=JPIM), INTENT(IN)    :: KVSET(KF_GP)
TYPE(GRID_VIEW),    INTENT(IN)    :: YDGP(:)

TYPE(TRGL_BUFFERS) :: YDBUFS

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRLTOG_VIEW',0,ZHOOK_HANDLE)

YDBUFS%LLTRGTOL = .FALSE.
CALL ALLOCATE_BUFFERS_CST(YDBUFS)
CALL GSTATS(1806, 0)
CALL TRGL_PROLOG(KF_FS, KF_GP, KVSET, YDBUFS)
CALL GSTATS(1806, 1)
CALL ALLOCATE_BUFFERS_SR(YDBUFS, KF_GP)

CALL TRLTOG_VIEW_COMM(PGLAT, KF_FS, KF_GP, KVSET, YDGP, YDBUFS)

IF (LHOOK) CALL DR_HOOK('TRLTOG_VIEW',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE TRLTOG_VIEW

SUBROUTINE TRLTOG_VIEW_COMM(PGLAT, KF_FS, KF_GP, KVSET, YDGP,YDBUFS)


!**** *TRLTOG_VIEW_COMM* - Transposition from latitudinal to grid-point structure

!     Purpose.
!     --------
!        Transposition of grid-point data from latitudinal structure to column structure, between
!        the inverse Fourier transform and grid-point calculations. This is the inverse of
!        TRGTOL_VIEW_COMM. Data that stay on this task are copied directly, the rest are exchanged
!        with MPI.

!     Explicit arguments :
!     --------------------
!        PGLAT    - latitudinal data after inverse FFT (input)
!        KF_FS    - number of fields in Fourier space
!        KF_GP    - total number of grid-point fields
!        KVSET(:) - V-set for each grid-point field
!        YDGP(:)  - views of blocked grid-point fields (output)
!        YDBUFS   - transposition buffer metadata, set up by TRGL_PROLOG

!     ------------------------------------------------------------------

USE MPL_MODULE,    ONLY: MPL_RECV, MPL_SEND, MPL_WAIT, JP_NON_BLOCKING_STANDARD, MPL_WAITANY, &
  &                      JP_BLOCKING_STANDARD, MPL_BARRIER, JP_BLOCKING_BUFFERED
USE TPM_GEN,       ONLY: NTRANS_SYNC_LEVEL, NSTACK_MEMORY_TR
USE TPM_DISTR,     ONLY: MTAGLG, NPRCIDS, MYPROC, NPROC
USE TRGL_MOD,      ONLY: TRGL_VARS, TRGL_ALLOCATE_VARS, TRGL_ALLOCATE_HEAP_BUFFER, &
  &                      TRGL_INIT_OFF_VARS, TGRL_INIT_PACKING_VARS
USE TRGL_VIEW_MOD, ONLY: TGRL_COPY_ZCOMBUF_VIEW, TGRL_COPY_PGLAT_VIEW

IMPLICIT NONE

REAL(KIND=JPRB),    INTENT(INOUT)         :: PGLAT(KF_FS,D%NLENGTF)
INTEGER(KIND=JPIM), INTENT(IN)            :: KF_FS
INTEGER(KIND=JPIM), INTENT(IN)            :: KF_GP
INTEGER(KIND=JPIM), INTENT(IN)            :: KVSET(KF_GP)
TYPE(GRID_VIEW),    INTENT(IN)            :: YDGP(:)
TYPE(TRGL_BUFFERS), INTENT(INOUT), TARGET :: YDBUFS

! LOCAL VARIABLES
TYPE(TRGL_VARS) :: YLVARS

INTEGER(KIND=JPIM) :: IREQ_SEND(NPROC)
INTEGER(KIND=JPIM) :: IREQ_RECV(NPROC)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IRECV
INTEGER(KIND=JPIM) :: ISEND, ITAG, JL, JFLD, INS, INR, JNR
INTEGER(KIND=JPIM) :: II,ILEN
INTEGER(KIND=JPIM) :: ISEND_FLD_START,ISEND_FLD_END

!     LOCAL ARRAYS
REAL(KIND=JPRB), TARGET :: ZCOMBUFS_STACK(-1:YDBUFS%ISENDCOUNT,MERGE (YDBUFS%INSEND,0,NSTACK_MEMORY_TR/=0))
REAL(KIND=JPRB), TARGET :: ZCOMBUFR_STACK(-1:YDBUFS%IRECVCOUNT,MERGE (YDBUFS%INRECV,0,NSTACK_MEMORY_TR/=0))

REAL(KIND=JPRB), ALLOCATABLE, TARGET, SAVE :: ZCOMBUFS_HEAP(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET, SAVE :: ZCOMBUFR_HEAP(:,:)

REAL(KIND=JPRB), POINTER, CONTIGUOUS :: ZCOMBUFS(:,:)
REAL(KIND=JPRB), POINTER, CONTIGUOUS :: ZCOMBUFR(:,:)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE_BAR
!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------
ASSOCIATE(KNSEND=>YDBUFS%INSEND, KNRECV=>YDBUFS%INRECV, KSENDTOT=>YDBUFS%ISENDTOT, &
  &       KRECVTOT=>YDBUFS%IRECVTOT, KSEND=>YDBUFS%ISEND, KRECV=>YDBUFS%IRECV, &
  &       KINDEX=>YDBUFS%IINDEX, KNDOFF=>YDBUFS%INDOFF)

IF (NSTACK_MEMORY_TR == 0) THEN
  CALL TRGL_ALLOCATE_HEAP_BUFFER(ZCOMBUFS_HEAP, YDBUFS%ISENDCOUNT, YDBUFS%INSEND)
  CALL TRGL_ALLOCATE_HEAP_BUFFER(ZCOMBUFR_HEAP, YDBUFS%IRECVCOUNT, YDBUFS%INRECV)

  ! Now, force the OS to allocate this shared array right now, not when it starts to be used which
  ! is an OPEN-MP loop, that would cause a threads synchronization lock :
  IF (YDBUFS%INSEND > 0 .AND. YDBUFS%ISENDCOUNT >=-1) ZCOMBUFS_HEAP(-1,1)=HUGE(1._JPRB)
  ZCOMBUFS (-1:,1:) => ZCOMBUFS_HEAP
  ZCOMBUFR (-1:,1:) => ZCOMBUFR_HEAP
ELSE
  ZCOMBUFS (-1:,1:) => ZCOMBUFS_STACK
  ZCOMBUFR (-1:,1:) => ZCOMBUFR_STACK
ENDIF

ITAG = MTAGLG

IF (LHOOK) CALL DR_HOOK('TRLTOG_VIEW_BAR',0,ZHOOK_HANDLE_BAR)
CALL GSTATS_BARRIER(762)
IF (LHOOK) CALL DR_HOOK('TRLTOG_VIEW_BAR',1,ZHOOK_HANDLE_BAR)

CALL GSTATS(805,0)

IF (NTRANS_SYNC_LEVEL <= 0) THEN
  !...Receive loop.........................................................
  DO INR=1,KNRECV
    IRECV=KRECV(INR)
    CALL MPL_RECV(ZCOMBUFR(-1:KRECVTOT(IRECV),INR), KSOURCE=NPRCIDS(IRECV), &
      &           KMP_TYPE=JP_NON_BLOCKING_STANDARD, KREQUEST=IREQ_RECV(INR), KTAG=ITAG, &
      &           CDSTRING='TRLTOG_VIEW_COMM: NON-BLOCKING IRECV' )
  ENDDO
ENDIF

CALL GSTATS(805,1)

CALL GSTATS(1806,0)
YDBUFS%LLINDER = .FALSE.
YDBUFS%LLPGPONLY = .FALSE.
CALL TRGL_ALLOCATE_VARS(YLVARS, KF_GP,KF_FS)
CALL GSTATS(1806,1)

! Copy local contribution

IF(KRECVTOT(MYPROC) > 0 )THEN
  CALL TRGL_INIT_OFF_VARS(YDBUFS,YLVARS,KVSET,KF_GP)
  CALL GSTATS(1604,0)
  CALL TGRL_COPY_PGLAT_VIEW(PGLAT, YDBUFS, YLVARS, YDGP)
  CALL GSTATS(1604,1)
ENDIF

! loop over the number of processors we need to communicate with.
! NOT MYPROC
!
! Now overlapping buffer packing/unpacking with sends/waits
! Time as if all communications to avoid double accounting

CALL GSTATS(805,0)

!  Pack+send loop.........................................................

ISEND_FLD_START = 1
ISEND_FLD_END   = KF_FS
DO INS=1,KNSEND
  ISEND=KSEND(INS)
  ILEN = KSENDTOT(ISEND)/KF_FS
  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JL,II)
  DO JL=1,ILEN
    II = KINDEX(KNDOFF(ISEND)+JL)
    DO JFLD=ISEND_FLD_START,ISEND_FLD_END
      ZCOMBUFS((JFLD-ISEND_FLD_START)*ILEN+JL,INS) = PGLAT(JFLD,II)
    ENDDO
  ENDDO
  !$OMP END PARALLEL DO
  ZCOMBUFS(-1,INS) = 1
  ZCOMBUFS(0,INS)  = KF_FS
  IF (NTRANS_SYNC_LEVEL <= 1) THEN
    CALL MPL_SEND(ZCOMBUFS(-1:KSENDTOT(ISEND),INS), KDEST=NPRCIDS(ISEND), &
      &           KMP_TYPE=JP_NON_BLOCKING_STANDARD, KREQUEST=IREQ_SEND(INS), KTAG=ITAG, &
      &           CDSTRING='TRLTOG_VIEW_COMM: NON-BLOCKING ISEND')
  ELSE
    CALL MPL_SEND(ZCOMBUFS(-1:KSENDTOT(ISEND),INS), KDEST=NPRCIDS(ISEND), &
      &           KMP_TYPE=JP_BLOCKING_BUFFERED, KTAG=ITAG, &
      &           CDSTRING='TRLTOG_VIEW_COMM: BLOCKING BUFFERED BSEND')
  ENDIF
ENDDO

!  Unpack loop.........................................................

CALL TGRL_INIT_PACKING_VARS(YDBUFS,YLVARS, KVSET, KF_GP)

DO JNR=1,KNRECV

  IF (NTRANS_SYNC_LEVEL <= 0) THEN
    CALL MPL_WAITANY(KREQUEST=IREQ_RECV(1:KNRECV), KINDEX=INR, &
      &              CDSTRING='TRLTOG_VIEW_COMM: WAIT FOR ANY RECEIVES')
  ELSE
    INR = JNR
    IRECV=KRECV(INR)
    CALL MPL_RECV(ZCOMBUFR(-1:KRECVTOT(IRECV),INR), KSOURCE=NPRCIDS(IRECV), &
          & KMP_TYPE=JP_BLOCKING_STANDARD, KTAG=ITAG, CDSTRING='TRLTOG_VIEW_COMM: BLOCKING RECV')
  ENDIF

  CALL TGRL_COPY_ZCOMBUF_VIEW(YDBUFS, INR, ZCOMBUFR, YDGP)

ENDDO

IF (NTRANS_SYNC_LEVEL <= 1) THEN
  IF(KNSEND > 0) THEN
    CALL MPL_WAIT(KREQUEST=IREQ_SEND(1:KNSEND),CDSTRING='TRLTOG_VIEW_COMM: WAIT FOR ISENDS')
  ENDIF
ENDIF

IF (NTRANS_SYNC_LEVEL >= 1) THEN
  CALL MPL_BARRIER(CDSTRING='TRLTOG_VIEW_COMM: BARRIER AT END')
ENDIF

CALL GSTATS(805,1)

CALL GSTATS_BARRIER2(762)

END ASSOCIATE
END SUBROUTINE TRLTOG_VIEW_COMM
END MODULE TRLTOG_VIEW_MOD
