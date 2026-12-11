# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

# Add tests for unusual edge cases that might trip up development of new features.

if( HAVE_MPI )
  set( cases "normal" )
  if( HAVE_FIELD_API )
    list( APPEND cases "field_api" )
  endif()
  foreach( case ${cases} )
    foreach( prec dp sp )
      foreach( platform cpu gpu )
        set( command ectrans-benchmark-${platform}-${prec} )
        if( case STREQUAL "field_api" )
          set( extra_args --field-api )
        else()
          set( extra_args "" )
        endif()
        if( TARGET ${command} )
            # Add test for the case where one task ends up with no local spectral coefficients
            # (nspec2 = 0)
            ecbuild_add_test( TARGET ectrans_test_edge_case_nspec2_eq_0_${case}_${platform}_${prec}
              COMMAND ${command}
              ARGS --truncation 2 --nprtrv 1 ${extra_args} --check 100
              MPI 4
              OMP 1
            )

            # Add test for the case where one task ends up with no local levels (nflevl = 0).
            ecbuild_add_test( TARGET ectrans_test_edge_case_nflevl_eq_0_${case}_${platform}_${prec}
              COMMAND ${command}
              ARGS --truncation 19 --nprtrv 2 ${extra_args} --check 1000
              MPI 2
              OMP 1
            )
        endif()
      endforeach()
    endforeach()
  endforeach()
endif()
