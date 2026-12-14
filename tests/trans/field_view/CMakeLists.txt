# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

# Tests of the field-view interface
if( HAVE_CPU )
  set( field_view_platform_tag "" )
else()
  set( field_view_platform_tag "gpu_" )
endif()
if( HAVE_DOUBLE_PRECISION )
  set( field_view_precision dp )
else()
  set( field_view_precision sp )
endif()

ecbuild_add_test( TARGET ectrans_test_field_view
  SOURCES test_field_view.F90
  LIBS ectrans_field_view_${field_view_platform_tag}${field_view_precision}
  LINKER_LANGUAGE Fortran )

# Spectral rows not owned by the V-set (IVSET) must be ignored by the inverse transform.
# This test needs two V-sets, i.e. an even number of MPI tasks.
if( HAVE_MPI )
  foreach( platform_tag "" "gpu_" )
    foreach( prec sp dp )
      set( lib ectrans_field_view_${platform_tag}${prec} )
      if( NOT TARGET ${lib} )
        continue()
      endif()

      set( libs ${lib} )
      if( platform_tag STREQUAL "gpu_" AND HAVE_ACC )
        list( APPEND libs OpenACC::OpenACC_Fortran )
      endif()

      set( exe ectrans_test_field_view_unowned_spectral_rows_${platform_tag}${prec} )
      ecbuild_add_executable( TARGET ${exe}
                              SOURCES test_field_view_unowned_spectral_rows.F90
                              LIBS ${libs}
                              LINKER_LANGUAGE Fortran
                              NOINSTALL )
      if( platform_tag STREQUAL "gpu_" )
        # The test manages device data itself, so compile it with OpenACC or OpenMP offload
        target_compile_definitions( ${exe} PRIVATE ${GPU_OFFLOAD}GPU )
        ectrans_target_omp_offload( ${exe} )
      endif()
      ecbuild_target_fortran_module_directory( TARGET ${exe}
          MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/module/${exe} )

      foreach( mpi 2 4 )
        ecbuild_add_test( TARGET ${exe}_mpi${mpi}
                          COMMAND ${exe}
                          MPI ${mpi}
                          OMP 1 )
      endforeach()
    endforeach()
  endforeach()
endif()
