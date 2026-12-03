! (C) Copyright 2000- ECMWF.
! (C) Copyright 2000- Meteo-France.
! 
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

SUBROUTINE SETUP_TRANS(KSMAX,KDGL,KDLON,KLOEN,LDSPLIT,PSTRET,&
&KTMAX,KRESOL,PWEIGHT,LDGRIDONLY,LDUSERPNM,LDKEEPRPNM,LDUSEFLT,&
&LDSPSETUPONLY,LDPNMONLY,LDUSEFFTW,LD_ALL_FFTW,&
&LDLL,LDSHIFTLL,CDIO_LEGPOL,CDLEGPOLFNAME,KLEGPOLPTR,KLEGPOLPTR_LEN)

!**** *SETUP_TRANS* - Setup transform package for specific resolution

!     Purpose.
!     --------
!     To setup for making spectral transforms. Each call to this routine
!     creates a new resolution up to a maximum of NMAX_RESOL set up in
!     SETUP_TRANS0. You need to call SETUP_TRANS0 before this routine can
!     be called.

!**   Interface.
!     ----------
!     CALL SETUP_TRANS(...)

!     Explicit arguments : KLOEN,LDSPLIT are optional arguments
!     --------------------
!     KSMAX - spectral truncation required
!     KDGL  - number of Gaussian latitudes
!     KDLON - number of points on each Gaussian latitude [2*KDGL]
!     KLOEN(:) - number of points on each Gaussian latitude [2*KDGL]
!     LDSPLIT - true if split latitudes in grid-point space [false]
!     KTMAX - truncation order for tendencies?
!     KRESOL - the resolution identifier
!     PWEIGHT - the weight per grid-point (for a weighted distribution);
!               Note, only seems to be used from within enkf

!     LDGRIDONLY - true if only grid space is required

!     KSMAX,KDGL,KTMAX and KLOEN are GLOBAL variables desribing the resolution
!     in spectral and grid-point space

!     LDSPLIT describe the distribution among processors of grid-point data and
!     has no relevance if you are using a single processor

!     PSTRET     - stretching factor - for the case the Legendre polynomials are
!                  computed on the stretched sphere - works with LSOUTHPNM
!     LDUSEFLT   - use Fast Legandre Transform (Butterfly algorithm)
!     LDUSERPNM  - Use Belusov algorithm to compute legendre pol. (else new alg.)
!     LDKEEPRPNM - Keep Legendre Polynomials (only applicable when using
!                  FLT, otherwise always kept)
!     LDPNMONLY  - Compute the Legendre polynomials only, not the FFTs.
!     LDUSEFFTW - Use FFTW for FFTs (option deprecated - FFTW is now mandatory)
!     LD_ALL_FFTW : T to transform all fields in one call, F to transforms fields one after another
!     LDLL                 - Setup second set of input/output latitudes
!                                 the number of input/output latitudes to transform is equal KDGL
!                                 or KDGL+2 in the case that includes poles + equator
!                                 the number of input/output longitudes to transform is 2*KDGL
!     LDSHIFTLL       - Shift output lon/lat data by 0.5*dx and 0.5*dy
!     CDIO_LEGPOL  - IO option on Legendre polinomials :  N.B. Only works for NPROC=1
!                    Options:
!                    'READF' -  read Leg.Pol. from file CDLEGPOLFNAME
!                    'WRITEF' - write Leg.Pol. to file CDLEGPOLFNAME
!                    'MEMBUF' - Leg. Pol provided in shared memory segment pointed to by KLEGPOLPTR of
!                               length KLEGPOLPTR_LEN
!     CDLEGPOLFNAME - file name for Leg.Pol. IO
!     KLEGPOLPTR    - pointer to Legendre polynomials memory segment
!     KLEGPOLPTR_LEN  - length of  Legendre polynomials memory segment

!     Method.
!     -------

!     Externals.  SET_RESOL   - set resolution
!     ----------  SETUP_DIMS  - setup distribution independent dimensions
!                 SUMP_TRANS_PRELEG - first part of setup of distr. environment
!                 SULEG - Compute Legandre polonomial and Gaussian
!                         Latitudes and Weights
!                 SUMP_TRANS - Second part of setup of distributed environment
!                 SHAREDMEM_CREATE - create memory buffer for Leg.pol.

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-03-03
!        Daan Degrauwe : Mar 2012 E'-zone dimensions
!        R. El Khatib 09-Aug-2012 %LAM in GEOM_TYPE
!        R. El Khatib 14-Jun-2013 PSTRET, LDPNMONLY, LENABLED
!        G. Mozdzynski : Oct 2014 Support f
!        N. Wedi       : Apr 2015 Support dual set of lat/lon
!        G. Mozdzynski : Jun 2015 Support alternative FFTs to FFTW
!        M.Hamrud/W.Deconinck : July 2015 IO options for Legenndre polynomials
!        R. El Khatib 07-Mar-2016 Better flexibility for Legendre polynomials computation in stretched mode
!        R. El Khatib  08-Jun-2023 LALL_FFTW for better flexibility
!     ------------------------------------------------------------------

! Only use of JPRB is for diagnostic print of backend precision
USE PARKIND1,                    ONLY: JPIM, JPRD, JPRB
USE, INTRINSIC :: ISO_C_BINDING, ONLY:  C_PTR, C_ASSOCIATED, C_SIZE_T

!ifndef INTERFACE

USE TPM_GEN,               ONLY: NOUT, MSETUP0, NCUR_RESOL, NDEF_RESOL, NMAX_RESOL, NPRINTLEV, &
  &                              LENABLED, NERR
USE TPM_DIM,               ONLY: R
USE TPM_DISTR,             ONLY: D, NPROC, MYSETW
USE TPM_GEOMETRY,          ONLY: G
USE TPM_FFT,               ONLY: TFFT, JP_FFT_BACKEND_FFTW, JP_FFT_BACKEND_FFT992
#ifdef WITH_FFT992
USE TPM_FFT992,            ONLY: T992, FFT992_RESOL
USE BLUESTEIN_MOD,         ONLY: BLUESTEIN_INIT
#endif
#ifdef WITH_FFTW
USE TPM_FFTW,              ONLY: TW, FFTW_RESOL, INIT_PLANS_FFTW
#endif
USE TPM_FLT,               ONLY: S, FLT_RESOL
USE TPM_CTL,               ONLY: C
USE SET_RESOL_MOD,         ONLY: SET_RESOL
USE SETUP_DIMS_MOD,        ONLY: SETUP_DIMS
USE SUMP_TRANS_MOD,        ONLY: SUMP_TRANS
USE SUMP_TRANS_PRELEG_MOD, ONLY: SUMP_TRANS_PRELEG
USE SULEG_MOD,             ONLY: SULEG
USE PRE_SULEG_MOD,         ONLY: PRE_SULEG
USE ABORT_TRANS_MOD,       ONLY: ABORT_TRANS
USE SHAREDMEM_MOD,         ONLY: SHAREDMEM_CREATE
USE YOMHOOK,               ONLY: LHOOK, DR_HOOK, JPHOOK
USE BACKENDS_MOD,          ONLY: JP_BACKEND_CPU_SP, JP_BACKEND_CPU_DP, Y_BACKENDS
USE RESOLS_MOD,            ONLY: Y_RESOLS
USE DEALLOC_RESOL_MOD,     ONLY: DEALLOC_RESOL
USE BACKEND_TEARDOWN_MOD,  ONLY: BACKEND_TEARDOWN

!endif INTERFACE

IMPLICIT NONE

! Dummy arguments

INTEGER(KIND=JPIM) ,INTENT(IN) :: KSMAX,KDGL
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(IN) :: KDLON
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(IN) :: KLOEN(:)
LOGICAL   ,OPTIONAL,INTENT(IN) :: LDSPLIT
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(IN) :: KTMAX
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(OUT):: KRESOL
REAL(KIND=JPRD)    ,OPTIONAL,INTENT(IN) :: PWEIGHT(:)
REAL(KIND=JPRD)    ,OPTIONAL,INTENT(IN) :: PSTRET
LOGICAL   ,OPTIONAL,INTENT(IN):: LDGRIDONLY
LOGICAL   ,OPTIONAL,INTENT(IN):: LDUSEFLT
LOGICAL   ,OPTIONAL,INTENT(IN):: LD_ALL_FFTW
LOGICAL   ,OPTIONAL,INTENT(IN):: LDUSERPNM
LOGICAL   ,OPTIONAL,INTENT(IN):: LDKEEPRPNM
LOGICAL   ,OPTIONAL,INTENT(IN):: LDSPSETUPONLY
LOGICAL   ,OPTIONAL,INTENT(IN):: LDPNMONLY
LOGICAL   ,OPTIONAL,INTENT(IN):: LDUSEFFTW
LOGICAL   ,OPTIONAL,INTENT(IN):: LDLL
LOGICAL   ,OPTIONAL,INTENT(IN):: LDSHIFTLL
CHARACTER(LEN=*),OPTIONAL,INTENT(IN):: CDIO_LEGPOL
CHARACTER(LEN=*),OPTIONAL,INTENT(IN):: CDLEGPOLFNAME
TYPE(C_PTR) ,OPTIONAL,INTENT(IN) :: KLEGPOLPTR
INTEGER(C_SIZE_T) ,OPTIONAL,INTENT(IN) :: KLEGPOLPTR_LEN

!ifndef INTERFACE

! Local variables
INTEGER(KIND=JPIM) :: JGL, JRES, IDEF_RESOL, I_BACKEND, IGLG, ILATS

LOGICAL :: LLP1,LLP2, LLSPSETUPONLY
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "user_clock.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SETUP_TRANS',0,ZHOOK_HANDLE)

IF(MSETUP0 == 0) THEN
  CALL ABORT_TRANS('SETUP_TRANS: SETUP_TRANS0 HAS TO BE CALLED BEFORE SETUP_TRANS')
ENDIF
LLP1 = NPRINTLEV>0
LLP2 = NPRINTLEV>1
IF(LLP1) WRITE(NOUT,*) '=== ENTER ROUTINE SETUP_TRANS ==='

! Allocate resolution dependent structures
IDEF_RESOL = NMAX_RESOL + 1
DO JRES = 1, NMAX_RESOL
  IF (.NOT. LENABLED(JRES)) THEN
    IDEF_RESOL = JRES
    EXIT
  ENDIF
ENDDO
IF (IDEF_RESOL > NMAX_RESOL) THEN
  CALL ABORT_TRANS('SETUP_TRANS:IDEF_RESOL > NMAX_RESOL')
ENDIF

IF (PRESENT(KRESOL)) THEN
  KRESOL=IDEF_RESOL
ENDIF

! Initialise global-transform, CPU backend-specific structures
#ifdef WITH_FFTW
IF (.NOT. ALLOCATED(FFTW_RESOL)) ALLOCATE(FFTW_RESOL(NMAX_RESOL))
#endif
IF (.NOT. ALLOCATED(FLT_RESOL)) ALLOCATE(FLT_RESOL(NMAX_RESOL))
#ifdef WITH_FFT992
IF (.NOT. ALLOCATED(FFT992_RESOL)) ALLOCATE(FFT992_RESOL(NMAX_RESOL))
#endif

! Determine backend
I_BACKEND = MERGE(JP_BACKEND_CPU_DP, JP_BACKEND_CPU_SP, JPRB == JPRD)

! Set the deallocator for this resolution
Y_RESOLS(IDEF_RESOL)%BACKEND = I_BACKEND
Y_RESOLS(IDEF_RESOL)%DESTROY => DEALLOC_RESOL

! If this is the first time this backend is used, set its backend teardown function and enable it
IF (.NOT. Y_BACKENDS(I_BACKEND)%ENABLED) THEN
  Y_BACKENDS(I_BACKEND)%ENABLED = .TRUE.
  Y_BACKENDS(I_BACKEND)%TEARDOWN => BACKEND_TEARDOWN
ENDIF

! Point at structures due to be initialized
CALL SET_RESOL(IDEF_RESOL,LDSETUP=.TRUE.)

IF(LLP1) WRITE(NOUT,*) '=== DEFINING RESOLUTION ',NCUR_RESOL



! Defaults for optional arguments


G%LREDUCED_GRID = .FALSE.
G%RSTRET=1.0_JPRD
D%LGRIDONLY = .FALSE.
D%LSPLIT = .FALSE.
D%LCPNMONLY=.FALSE.
S%LUSE_BELUSOV=.TRUE. ! use Belusov algorithm to compute RPNM array instead of per m
S%LKEEPRPNM=.FALSE. ! Keep Legendre polonomials (RPNM)
S%LUSEFLT=.FALSE. ! Use fast legendre transforms
#ifdef WITH_FFTW
TW%LALL_FFTW=.FALSE. ! transform fields one at a time
#endif
TFFT%IFFT_BACKEND = JP_FFT_BACKEND_FFTW
LLSPSETUPONLY = .FALSE. ! Only create distributed spectral setup
S%LDLL = .FALSE. ! use mapping to/from second set of latitudes
S%LSHIFTLL = .FALSE. ! shift output lat-lon by 0.5dx, 0.5dy
C%LREAD_LEGPOL = .FALSE.
C%LWRITE_LEGPOL = .FALSE.


! NON-OPTIONAL ARGUMENTS
R%NSMAX = KSMAX
R%NDGL  = KDGL
! E'-defaults
R%NNOEXTZL=0
R%NNOEXTZG=0

! IMPLICIT argument :
G%LAM = .FALSE.

IF(PRESENT(KDLON)) THEN
  R%NDLON = KDLON
ELSE
  R%NDLON = 2*R%NDGL
ENDIF

IF(PRESENT(LDLL)) THEN
  S%LDLL=LDLL
  IF( LDLL ) THEN
    S%NDLON=R%NDLON
    ! account for pole + equator
    R%NDGL=R%NDGL+2
    IF(PRESENT(LDSHIFTLL)) THEN
      S%LSHIFTLL = LDSHIFTLL
      ! geophysical (shifted) lat-lon without pole and equator
      IF(S%LSHIFTLL) R%NDGL=R%NDGL-2
    ENDIF
    S%NDGL=R%NDGL
  ENDIF
ENDIF

IF (R%NDGL <= 0 .OR. MOD(R%NDGL,2) /= 0) THEN
  CALL ABORT_TRANS ('SETUP_TRANS: KDGL IS NOT A POSITIVE, EVEN NUMBER')
ENDIF

! Optional arguments

ALLOCATE(G%NLOEN(R%NDGL))
IF(LLP2)WRITE(NOUT,9) 'NLOEN   ',SIZE(G%NLOEN   ),SHAPE(G%NLOEN   )
IF(PRESENT(KLOEN)) THEN
  IF( MINVAL(KLOEN(:)) <= 0 )THEN
     CALL ABORT_TRANS ('SETUP_TRANS: KLOEN INVALID (ONE or MORE POINTS <= 0)')
  ENDIF
  R%NDLON=MAXVAL(KLOEN(:))
  DO JGL=1,R%NDGL
    IF(KLOEN(JGL) /= R%NDLON) THEN
      G%LREDUCED_GRID = .TRUE.
      EXIT
    ENDIF
  ENDDO
ENDIF

IF (G%LREDUCED_GRID) THEN
  G%NLOEN(:) = KLOEN(1:R%NDGL)
ELSE
  G%NLOEN(:) = R%NDLON
ENDIF

IF(PRESENT(LDSPLIT)) THEN
  D%LSPLIT = LDSPLIT
ENDIF

IF(PRESENT(KTMAX)) THEN
  R%NTMAX = KTMAX
ELSE
  R%NTMAX = R%NSMAX
ENDIF

IF(PRESENT(PWEIGHT)) THEN
  D%LWEIGHTED_DISTR = .TRUE.
  IF( D%LWEIGHTED_DISTR .AND. .NOT.D%LSPLIT )THEN
    CALL ABORT_TRANS('SETUP_TRANS: LWEIGHTED_DISTR=T AND LSPLIT=F NOT SUPPORTED')
  ENDIF
  IF(SIZE(PWEIGHT) /= SUM(G%NLOEN(:)) )THEN
    CALL ABORT_TRANS('SETUP_TRANS:SIZE(PWEIGHT) /= SUM(G%NLOEN(:))')
  ENDIF
  IF( MINVAL(PWEIGHT(:)) < 0.0_JPRD )THEN
    CALL ABORT_TRANS('SETUP_TRANS: INVALID WEIGHTS')
  ENDIF
  ALLOCATE(D%RWEIGHT(SIZE(PWEIGHT)))
  D%RWEIGHT(:)=PWEIGHT(:)
ELSE
  D%LWEIGHTED_DISTR = .FALSE.
ENDIF

IF(PRESENT(LDGRIDONLY)) THEN
  D%LGRIDONLY=LDGRIDONLY
ENDIF

IF(PRESENT(LDSPSETUPONLY)) THEN
  LLSPSETUPONLY=LDSPSETUPONLY
ENDIF

IF(PRESENT(LDPNMONLY)) THEN
  D%LCPNMONLY=LDPNMONLY
ENDIF

IF(PRESENT(LDUSEFFTW)) THEN
  IF (LDUSEFFTW) THEN
#ifdef WITH_FFTW
    TFFT%IFFT_BACKEND = JP_FFT_BACKEND_FFTW
#else
    CALL ABORT_TRANS('SETUP_TRANS: FFTW backend requested but FFTW is not enabled in this build')
#endif
  ELSE
#ifdef WITH_FFT992
    TFFT%IFFT_BACKEND = JP_FFT_BACKEND_FFT992
#else
    CALL ABORT_TRANS('SETUP_TRANS: non-FFTW backend requested but FFT992 is not enabled in this build')
#endif
  ENDIF
ENDIF

! Setup distribution independent dimensions
CALL SETUP_DIMS

IF(PRESENT(LD_ALL_FFTW)) THEN
#ifdef WITH_FFTW
  TW%LALL_FFTW=LD_ALL_FFTW
#else
  IF(LD_ALL_FFTW) THEN
    CALL ABORT_TRANS('SETUP_TRANS: LD_ALL_FFTW requires FFTW support in this build')
  ENDIF
#endif
ENDIF

S%LSOUTHPNM=.FALSE.
IF(PRESENT(PSTRET)) THEN
  IF (ABS(PSTRET-1.0_JPRD)>100._JPRD*EPSILON(1._JPRD)) THEN
    G%RSTRET=PSTRET
    S%LSOUTHPNM=.TRUE.
    R%NLEI3=2*R%NLEI3 ! double
  ENDIF
ENDIF

IF(PRESENT(CDIO_LEGPOL)) THEN
  IF(NPROC > 1) CALL  ABORT_TRANS('SETUP_TRANS:CDIO_LEGPOL OPTIONS ONLY FOR NPROC=1 ')
  IF(R%NSMAX > 511 ) S%LUSEFLT = .TRUE. !To save IO and memory
  IF(TRIM(CDIO_LEGPOL) == 'readf' .OR. TRIM(CDIO_LEGPOL) == 'READF' ) THEN
    IF(.NOT.PRESENT(CDLEGPOLFNAME)) CALL  ABORT_TRANS('SETUP_TRANS: CDLEGPOLFNAME ARGUMENT MISSING')
    C%LREAD_LEGPOL = .TRUE.
    C%CLEGPOLFNAME = TRIM(CDLEGPOLFNAME)
    C%CIO_TYPE='file'
  ELSEIF(TRIM(CDIO_LEGPOL) == 'writef' .OR. TRIM(CDIO_LEGPOL) == 'WRITEF') THEN
    IF(.NOT.PRESENT(CDLEGPOLFNAME)) CALL  ABORT_TRANS('SETUP_TRANS: CDLEGPOLFNAME ARGUMENT MISSING')
    C%LWRITE_LEGPOL = .TRUE.
    C%CLEGPOLFNAME = TRIM(CDLEGPOLFNAME)
    C%CIO_TYPE='file'
  ELSEIF(TRIM(CDIO_LEGPOL) == 'membuf' .OR. TRIM(CDIO_LEGPOL) == 'MEMBUF') THEN
    IF(.NOT.PRESENT(KLEGPOLPTR)) CALL  ABORT_TRANS('SETUP_TRANS: KLEGPOLPTR  ARGUMENT MISSING')
    IF(.NOT.C_ASSOCIATED(KLEGPOLPTR))  CALL  ABORT_TRANS('SETUP_TRANS: KLEGPOLPTR NULL POINTER')
    IF(.NOT.PRESENT(KLEGPOLPTR_LEN)) CALL  ABORT_TRANS('SETUP_TRANS: KLEGPOLPTR_LEN ARGUMENT MISSING')
    C%LREAD_LEGPOL = .TRUE.
    C%CIO_TYPE='mbuf'
    CALL SHAREDMEM_CREATE( C%STORAGE,KLEGPOLPTR,KLEGPOLPTR_LEN)
  ELSE
    WRITE(NERR,*) 'CDIO_LEGPOL ', TRIM(CDIO_LEGPOL)
    CALL  ABORT_TRANS('SETUP_TRANS:CDIO_LEGPOL UNKNOWN METHOD ')
  ENDIF
ENDIF

IF(PRESENT(LDUSEFLT)) THEN
  S%LUSEFLT=LDUSEFLT
ENDIF
IF(PRESENT(LDUSERPNM)) THEN
  S%LUSE_BELUSOV=LDUSERPNM
ENDIF
IF(PRESENT(LDKEEPRPNM)) THEN
  IF(S%LUSEFLT) THEN
    IF(LDKEEPRPNM.AND..NOT.LDUSERPNM) THEN
      CALL ABORT_TRANS('SETUP_TRANS: LDKEEPRPNM=true with LDUSERPNM=false')
    ENDIF
  ENDIF
  S%LKEEPRPNM=LDKEEPRPNM
ENDIF
!     Setup resolution dependent structures
!     -------------------------------------

! First part of setup of distributed environment
CALL SUMP_TRANS_PRELEG

IF( .NOT.LLSPSETUPONLY ) THEN

! Compute Legendre polonomial and Gaussian Latitudes and Weights
  CALL SULEG

! Second part of setup of distributed environment
  CALL SUMP_TRANS
  CALL GSTATS(1802,0)

! Initialize Fast Fourier Transform package
  IF (.NOT. D%LCPNMONLY .AND. .NOT. D%LGRIDONLY) THEN
    IF (TFFT%IFFT_BACKEND == JP_FFT_BACKEND_FFTW) THEN
#ifdef WITH_FFTW
      CALL INIT_PLANS_FFTW(R%NDLON+R%NNOEXTZL)
#else
      CALL ABORT_TRANS('SETUP_TRANS: FFTW backend requested but FFTW is not enabled in this build')
#endif
    ELSEIF (TFFT%IFFT_BACKEND == JP_FFT_BACKEND_FFT992) THEN
#ifdef WITH_FFT992
      ALLOCATE(T992%TRIGS(R%NDLON+R%NNOEXTZL,D%NDGL_FS))
      ALLOCATE(T992%NFAX(19,D%NDGL_FS))
      ALLOCATE(T992%LUSEFFT992(D%NDGL_FS))
      T992%LUSEFFT992(:)=.FALSE.
      T992%LBLUESTEIN=.FALSE.
      ILATS=0
      DO JGL=1,D%NDGL_FS
        IGLG = D%NPTRLS(MYSETW)+JGL-1
        IF (G%NLOEN(IGLG)+R%NNOEXTZL > 1) THEN
          CALL SET99B(T992%TRIGS(1,JGL),T992%NFAX(1,JGL),G%NLOEN(IGLG)+R%NNOEXTZL,T992%LUSEFFT992(JGL))
          IF(.NOT.T992%LUSEFFT992(JGL)) THEN
            ILATS=ILATS+1
            T992%LBLUESTEIN=.TRUE.
          ENDIF
        ENDIF
      ENDDO

      IF( ILATS > 0 ) THEN
        T992%TB%NDLON = R%NDLON+R%NNOEXTZL
        T992%TB%NLAT_COUNT = ILATS
        ALLOCATE(T992%TB%NLATS(ILATS))
        ILATS = 0
        DO JGL=1,D%NDGL_FS
          IGLG = D%NPTRLS(MYSETW)+JGL-1
          IF (G%NLOEN(IGLG)+R%NNOEXTZL > 1 .AND. .NOT.T992%LUSEFFT992(JGL)) THEN
            ILATS = ILATS+1
            T992%TB%NLATS(ILATS) = G%NLOEN(IGLG)+R%NNOEXTZL
          ENDIF
        ENDDO
        CALL BLUESTEIN_INIT(T992%TB)
      ENDIF
#else
      CALL ABORT_TRANS('SETUP_TRANS: non-FFTW backend requested but FFT992 is not enabled in this build')
#endif
    ELSE
      CALL ABORT_TRANS('SUEFFT: unknown FFT backend requested')
    ENDIF
  ENDIF
  CALL GSTATS(1802,1)
ELSE
  CALL PRE_SULEG
ENDIF

! Signal the current resolution is active
LENABLED(IDEF_RESOL)=.TRUE.
NDEF_RESOL = COUNT(LENABLED)

IF(LLP1) THEN
  IF (JPRB == JPRD) THEN
    WRITE(NOUT,'(A)') "CPU double precision version"
  ELSE
    WRITE(NOUT,'(A)') "CPU single precision version"
  ENDIF
  IF (TFFT%IFFT_BACKEND == JP_FFT_BACKEND_FFTW) THEN
    WRITE(NOUT,'(A)') "Using FFTW FFT backend"
  ELSEIF (TFFT%IFFT_BACKEND == JP_FFT_BACKEND_FFT992) THEN
    WRITE(NOUT,'(A)') "Using FFT992 FFT backend"
  ENDIF
  WRITE(NOUT,'(A)')
ENDIF

IF (LHOOK) CALL DR_HOOK('SETUP_TRANS',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!endif INTERFACE

END SUBROUTINE SETUP_TRANS
