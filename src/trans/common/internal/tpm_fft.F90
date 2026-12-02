! (C) Copyright 2026- ECMWF.
! (C) Copyright 2026- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.

MODULE TPM_FFT

USE EC_PARKIND, ONLY: JPIM

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JP_FFT_BACKEND_FFT992 = 1
INTEGER(KIND=JPIM), PARAMETER :: JP_FFT_BACKEND_FFTW = 2

SAVE

TYPE FFT_TYPE
  INTEGER(KIND=JPIM) :: IFFT_BACKEND
END TYPE

TYPE(FFT_TYPE), ALLOCATABLE, TARGET :: FFT_RESOL(:)
TYPE(FFT_TYPE), POINTER :: TFFT

END MODULE TPM_FFT
