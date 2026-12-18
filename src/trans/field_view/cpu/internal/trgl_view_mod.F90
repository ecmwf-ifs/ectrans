! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

MODULE TRGL_VIEW_MOD

USE PARKIND1,                             ONLY: JPIM, JPRB
USE TRGL_MOD,                             ONLY: TRGL_BUFFERS, TRGL_VARS
USE ECTRANS_FIELD_VIEW_INTERNAL_UTIL_MOD, ONLY: GRID_VIEW
USE TPM_TRANS,                            ONLY: NGPBLKS

IMPLICIT NONE

CONTAINS

SUBROUTINE TGRL_COPY_ZCOMBUF_VIEW(YDBUFS, INRS, ZCOMBUF, YDGP)

  !**** *TGRL_COPY_ZCOMBUF_VIEW* - Copy between grid-point views and a communication buffer

  !     Purpose.
  !     --------
  !        Copy data between the grid-point views and the communication buffer for one remote task.
  !        If YDBUFS%LLTRGTOL is true (TRGTOL), the grid-point data are packed into the buffer,
  !        otherwise (TRLTOG) the buffer is unpacked into the grid-point views.

  !     Explicit arguments :
  !     --------------------
  !        YDBUFS       - transposition buffer metadata, set up by TRGL_PROLOG
  !        INRS         - index of the send (TRGTOL) or receive (TRLTOG) buffer
  !        ZCOMBUF(:,:) - communication buffers, dimensioned (-1:count, buffer). Elements -1 and 0
  !                       hold the first and last field index (input/output)
  !        YDGP(:)      - views of grid-point fields (input/output)

  !     ------------------------------------------------------------------

  TYPE(TRGL_BUFFERS), INTENT(INOUT)                      :: YDBUFS
  INTEGER(KIND=JPIM), INTENT(IN)                         :: INRS
  REAL(KIND=JPRB),    INTENT(INOUT), POINTER, CONTIGUOUS :: ZCOMBUF(:,:)
  TYPE(GRID_VIEW),    INTENT(IN)                         :: YDGP(:)

  !Local variables
  INTEGER(KIND=JPIM) :: I_FLD_START,I_FLD_END
  INTEGER(KIND=JPIM) :: IFIRST, ILAST
  INTEGER(KIND=JPIM) :: JJ,JI,JK,IFLDT, JBLK, IPOS
  REAL(KIND=JPRB), POINTER :: ZZ(:,:)

  ASSOCIATE(IFLDA=>YDBUFS%IFLDA,IPOSPLUS=>YDBUFS%IPOSPLUS, &
    &JPOS=>YDBUFS%IJPOS, ISETW=>YDBUFS%ISETW,KGPTRSEND =>YDBUFS%IGPTRSEND)

  IPOS=IPOSPLUS(INRS)
  I_FLD_START = ZCOMBUF(-1,INRS)
  I_FLD_END   = ZCOMBUF(0,INRS)

  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IFLDT,IFIRST,ILAST,JK,JJ,JI,JBLK,ZZ)
  DO JJ=I_FLD_START,I_FLD_END
    IFLDT=IFLDA(JJ,INRS)
    ZZ=>YDGP (IFLDT)%P
    DO JBLK=1,NGPBLKS
      IFIRST = KGPTRSEND(1,JBLK,ISETW(INRS))
      IF(IFIRST > 0) THEN
        ILAST = KGPTRSEND(2,JBLK,ISETW(INRS))
          DO JK=IFIRST,ILAST
            JI=(JJ-I_FLD_START)*IPOS+JPOS(JBLK,INRS)+JK-IFIRST+1
            IF (YDBUFS%LLTRGTOL) THEN
              ZCOMBUF(JI,INRS) = ZZ(JK,JBLK)
            ELSE
              ZZ(JK,JBLK) = ZCOMBUF(JI,INRS)
            ENDIF
          ENDDO
      ENDIF
    ENDDO
  ENDDO
  !$OMP END PARALLEL DO

  END ASSOCIATE
END SUBROUTINE TGRL_COPY_ZCOMBUF_VIEW

SUBROUTINE TGRL_COPY_PGLAT_VIEW(PGLAT, YDBUFS, YLVARS, YDGP)

  !**** *TGRL_COPY_PGLAT_VIEW* - Copy local data between grid-point views and PGLAT

  !     Purpose.
  !     --------
  !        Copy the part of the transposition that stays on this task directly between the
  !        grid-point views and the latitudinal array. If YDBUFS%LLTRGTOL is true (TRGTOL), the
  !        grid-point data are copied into PGLAT, otherwise (TRLTOG) PGLAT is copied into the
  !        grid-point views.

  !     Explicit arguments :
  !     --------------------
  !        PGLAT(:,:) - latitudinal (Fourier-space) data, dimensioned (field, point) (input/output)
  !        YDBUFS     - transposition buffer metadata, set up by TRGL_PROLOG
  !        YLVARS     - field and block offsets, set up by TRGL_INIT_OFF_VARS
  !        YDGP(:)    - views of grid-point fields (input/output)

  !     ------------------------------------------------------------------

  USE PARKIND1,  ONLY: JPIB
  USE TPM_DISTR, ONLY: MYSETW, MYPROC

  IMPLICIT NONE

  REAL(KIND=JPRB),    INTENT(INOUT) :: PGLAT(:,:)
  TYPE(TRGL_BUFFERS), INTENT(INOUT) :: YDBUFS
  TYPE(TRGL_VARS),    INTENT(INOUT) :: YLVARS
  TYPE(GRID_VIEW),    INTENT(IN)    :: YDGP(:)


    !Local variables
  INTEGER(KIND=JPIM) :: IFIRST, ILAST, IFLD, IPOS, JBLK, JK
  INTEGER(KIND=JPIB) :: JFLD64
  REAL(KIND=JPRB), POINTER :: ZZ(:,:)

  ASSOCIATE(IFLDOFF=>YLVARS%IFLDOFF, IGPTROFF=>YLVARS%IGPTROFF, &
    &       KINDEX=>YDBUFS%IINDEX, &
    &       KNDOFF=>YDBUFS%INDOFF, KGPTRSEND =>YDBUFS%IGPTRSEND, IFLDS=>YDBUFS%IFLDS)

#ifdef __NEC__
  ! Loops inversion is still better on Aurora machines, according to CHMI. REK.
  !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(JFLD64,JBLK,JK,IFLD,IPOS,IFIRST,ILAST,ZZ)
#else
  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD64,JBLK,JK,IFLD,IPOS,IFIRST,ILAST,ZZ)
#endif
  DO JBLK=1,NGPBLKS
    IFIRST = KGPTRSEND(1,JBLK,MYSETW)
    IF(IFIRST > 0) THEN
      ILAST = KGPTRSEND(2,JBLK,MYSETW)
      ! Address PGLAT over 64 bits because its size may exceed 2 GB for big data and
      ! small number of tasks.

        DO JFLD64=1,IFLDS
          IFLD = IFLDOFF(JFLD64)
          ZZ=>YDGP (IFLD)%P
          !DIR$ VECTOR ALWAYS
          DO JK=IFIRST,ILAST
            IPOS = KNDOFF(MYPROC)+IGPTROFF(JBLK)+JK-IFIRST+1
            IF (YDBUFS%LLTRGTOL) THEN
              PGLAT(JFLD64,KINDEX(IPOS)) = ZZ(JK, JBLK)
            ELSE
              ZZ(JK, JBLK) = PGLAT(JFLD64,KINDEX(IPOS))
            ENDIF
          ENDDO
        ENDDO
    ENDIF
  ENDDO
  !$OMP END PARALLEL DO

  END ASSOCIATE
END SUBROUTINE TGRL_COPY_PGLAT_VIEW

END MODULE TRGL_VIEW_MOD
