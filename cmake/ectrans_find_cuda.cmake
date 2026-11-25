# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

macro( ectrans_find_cuda )
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
      ecbuild_info("CMAKE_CUDA_ARCHITECTURES not defined, using 80")
      set(CMAKE_CUDA_ARCHITECTURES 80)
    endif()
    check_language(CUDA)
    if ( NOT CMAKE_CUDA_COMPILER )
      set( HAVE_CUDA 0 )
    else()
      enable_language(CUDA)
      set( HAVE_CUDA 1 )
      find_package( CUDAToolkit )
      if( NOT TARGET CUDA::cublas )
        ecbuild_info("No target CUDA::cublas")
        set( HAVE_CUDA 0 )
      endif()
      if( NOT TARGET CUDA::cufft )
        ecbuild_info("No target CUDA::cufft")
        set( HAVE_CUDA 1 )
      endif()
      ecbuild_info( "cuda arch               : [${CMAKE_CUDA_ARCHITECTURES}]" )
      ecbuild_info( "cublas                  : [${CUDA_cublas_LIBRARY}]" )
      ecbuild_info( "cufft                   : [${CUDA_cufft_LIBRARY}]" )
      set( ECTRANS_GPU_HIP_LIBRARIES CUDA::cufft CUDA::cublas CUDA::cudart )
      if( CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC|PGI" )
        # tpm_stats.F90 uses NVHPC's Fortran 'nvtx' module. Its library was renamed in NVHPC 26.9.
        # Link it by name rather than with -cudalib=nvtx, which fails to link with GPU_STATIC.
        if( CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 26.9 )
          list( APPEND ECTRANS_GPU_HIP_LIBRARIES nvhpcwrapnvtx )
        else()
          list( APPEND ECTRANS_GPU_HIP_LIBRARIES nvhpcnvtx )
        endif()
      endif()
    endif()
endmacro()
