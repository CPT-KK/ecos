# CMake configuration for ECOS

cmake_minimum_required(VERSION 3.5)

project(ecos
        VERSION 2.0.8
        LANGUAGES C)

# Options
option(USE_LONG "Whether to use Long or Int for index type." ON)
option(ECOS_ENABLE_EXPCONE "Whether to compile exponential cone support." ON)
set(ECOS_PROFILING_LEVEL "" CACHE STRING "Override the default ECOS profiling level.")

# Set compiler flags
set(DEBUG_OPTIONS "")
set(RELEASE_OPTIONS "")

if(MSVC)
    list(APPEND DEBUG_OPTIONS "/Od" "/Wall")
    list(APPEND RELEASE_OPTIONS "/O2")
else()
    list(APPEND DEBUG_OPTIONS "-O0" "-Wall" "-Wextra")
    list(APPEND RELEASE_OPTIONS "-O3")
endif()

# Add the ECOS headers
set(ecos_headers
    "${CMAKE_CURRENT_SOURCE_DIR}/external/SuiteSparse_config/SuiteSparse_config.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/cone.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/ctrlc.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/data.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/ecos.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/ecos_bb.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/equil.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/expcone.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/glblopts.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/kkt.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/spla.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/splamm.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/timer.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/wright_omega.h"
)

set(ecos_sources
    # AMD
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_1.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_2.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_aat.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_control.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_defaults.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_dump.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_global.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_info.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_order.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_post_tree.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_postorder.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_preprocess.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/external/amd/src/amd_valid.c"

    # LDL
    "${CMAKE_CURRENT_SOURCE_DIR}/external/ldl/src/ldl.c"

    # ECOS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/cone.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/ctrlc.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/ecos.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/equil.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/expcone.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/kkt.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/preproc.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/spla.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/splamm.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/timer.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/wright_omega.c"

    # ECOS BB
    "${CMAKE_CURRENT_SOURCE_DIR}/ecos_bb/ecos_bb.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/ecos_bb/ecos_bb_preproc.c"
)

if(NOT ECOS_ENABLE_EXPCONE)
    list(REMOVE_ITEM ecos_sources
        "${CMAKE_CURRENT_SOURCE_DIR}/src/expcone.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/wright_omega.c"
    )
endif()

# ECOS library
add_library(ecos SHARED ${ecos_headers} ${ecos_sources})
set_target_properties(ecos PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)

# Set compiler options and definitions
target_compile_options(ecos PRIVATE "$<$<CONFIG:DEBUG>:${DEBUG_OPTIONS}>")
target_compile_options(ecos PRIVATE "$<$<CONFIG:RELEASE>:${RELEASE_OPTIONS}>")
target_compile_definitions(ecos PUBLIC CTRLC=1)
if(USE_LONG)
    target_compile_definitions(ecos PUBLIC LDL_LONG DLONG)
endif()
if(NOT ECOS_ENABLE_EXPCONE)
    target_compile_definitions(ecos PUBLIC ECOS_NO_EXPCONE)
endif()
if(NOT "${ECOS_PROFILING_LEVEL}" STREQUAL "")
    target_compile_definitions(ecos PUBLIC PROFILING=${ECOS_PROFILING_LEVEL})
endif()

# Link math library
if(NOT MSVC)
    target_link_libraries(ecos PRIVATE m)
endif()

target_include_directories(ecos
    PUBLIC 
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/external/amd/include>"
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/external/ldl/include>"
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/external/SuiteSparse_config>"
    "$<INSTALL_INTERFACE:$<INSTALL_PREFIX>/${CMAKE_INSTALL_INCLUDEDIR}/ecos>"
)

# Installation
include(GNUInstallDirs)

install(TARGETS ecos
        EXPORT  ${PROJECT_NAME}
        ARCHIVE       DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        LIBRARY       DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME       DESTINATION "${CMAKE_INSTALL_BINDIR}"
)

install(FILES ${ecos_headers} DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/ecos")

# Create CMake packages for the build directory
include(CMakePackageConfigHelpers)

export(EXPORT ${PROJECT_NAME}
  FILE "${CMAKE_CURRENT_BINARY_DIR}/ecos-targets.cmake"
  NAMESPACE ecos::
)

file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/ecos-config.cmake "include(\"\${CMAKE_CURRENT_LIST_DIR}/ecos-targets.cmake\")\n")

# Create CMake packages for the install directory
set(ConfigPackageLocation ${CMAKE_INSTALL_LIBDIR}/cmake/ecos)

install(EXPORT ${PROJECT_NAME}
        FILE ecos-targets.cmake
        NAMESPACE ecos::
        DESTINATION ${ConfigPackageLocation}
)

install(FILES ${CMAKE_CURRENT_BINARY_DIR}/ecos-config.cmake
        DESTINATION ${ConfigPackageLocation}
)

include(CTest)
if(BUILD_TESTING)
    set(ecos_test_generated_sources
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/qcml_utils.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/norm/norm.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/sq_norm/sq_norm.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/sum_sq/sum_sq.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/quad_over_lin/quad_over_lin.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated/inv_pos/inv_pos.c"
    )

    add_executable(ecostester
        "${CMAKE_CURRENT_SOURCE_DIR}/test/ecostester.c"
        ${ecos_test_generated_sources}
    )
    target_include_directories(ecostester PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/test"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/generated"
    )
    target_link_libraries(ecostester PRIVATE ecos)
    add_test(NAME ecostester COMMAND ecostester)

    add_executable(ecos_bb_test "${CMAKE_CURRENT_SOURCE_DIR}/test/bb_test.c")
    target_include_directories(ecos_bb_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
    target_link_libraries(ecos_bb_test PRIVATE ecos)
    add_test(NAME ecos_bb_test COMMAND ecos_bb_test)

    add_executable(ecos_solve_benchmark
        "${CMAKE_CURRENT_SOURCE_DIR}/test/benchmark_solve.c"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/benchmark_data/registry.c"
    )
    target_include_directories(ecos_solve_benchmark PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/test"
    )
    target_link_libraries(ecos_solve_benchmark PRIVATE ecos)

    add_executable(kkt_cache_test "${CMAKE_CURRENT_SOURCE_DIR}/test/kkt_cache_test.c")
    target_link_libraries(kkt_cache_test PRIVATE ecos)
    add_test(NAME kkt_cache_test COMMAND kkt_cache_test)
endif()
