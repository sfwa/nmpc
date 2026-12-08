# SPDX-License-Identifier: MIT

if(CONFIG_SFWA_NMPC)
    zephyr_include_directories(../include)
    if(DEFINED CONFIG_SFWA_NMPC_EIGEN_UNROLLING_LIMIT AND CONFIG_SFWA_NMPC_EIGEN_UNROLLING_LIMIT GREATER_EQUAL 0)
        zephyr_compile_definitions(EIGEN_UNROLLING_LIMIT=${CONFIG_SFWA_NMPC_EIGEN_UNROLLING_LIMIT})
    endif()
endif()
