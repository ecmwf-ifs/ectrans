# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

set( test_list
  ectrans_test_trans_api_dist_grid
  ectrans_test_trans_api_dist_grid_gridonly
  ectrans_test_trans_api_dist_grid_oversized_pgpg
)

generate_api_test_suite( SUITE_NAME dist_grid_test_suite
                         TESTS ${test_list}
                         MPIxOMPS 0x1 0x8 1x1 1x8 2x1 2x8
                         BACKENDS cpu_sp cpu_dp gpu_sp gpu_dp )
