cmake_minimum_required(VERSION 3.16)
project(odrpack95 VERSION 3.4.0 LANGUAGES C Fortran)

# Enable testing
enable_testing()

# Default build type
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Option flags for examples and tests
option(BUILD_EXAMPLES "Build examples" OFF)
option(BUILD_TESTS "Build tests" OFF)
option(BUILD_SHARED "Build a shared library" OFF)
option(BUILD_BENCHMARK "Build BLAS run-time benchmark" OFF)
set(BLAS_OPTION "auto" CACHE STRING "BLAS library to use (auto, openblas, or refblas)")
set_property(CACHE BLAS_OPTION PROPERTY STRINGS "auto" "openblas" "refblas")

# Include directory
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/c/include)

# BLAS detection
set(BLAS_FOUND FALSE)
set(BLAS_SOURCE "")
set(REF_BLAS_SOURCE
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/dasum.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/daxpy.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/dcopy.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/ddot.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/dnrm2.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/drot.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/drotg.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/dscal.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/dswap.f
    ${CMAKE_CURRENT_SOURCE_DIR}/external/blas/idamax.f
)

if(BLAS_OPTION STREQUAL "refblas")
    message(STATUS "`Reference BLAS` selected.")
    set(BLAS_SOURCE ${REF_BLAS_SOURCE})

elseif(BLAS_OPTION STREQUAL "openblas")
    message(STATUS "`OpenBLAS` selected.")
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(OPENBLAS openblas)
    endif()
    
    if(OPENBLAS_FOUND)
        set(BLAS_LIBRARIES ${OPENBLAS_LIBRARIES})
        set(BLAS_FOUND TRUE)
    else()
        find_library(OPENBLAS_LIB openblas)
        if(OPENBLAS_LIB)
            set(BLAS_LIBRARIES ${OPENBLAS_LIB})
            set(BLAS_FOUND TRUE)
        endif()
    endif()
    
    if(NOT BLAS_FOUND)
        message(FATAL_ERROR "OpenBLAS library not found. Install OpenBLAS or select another BLAS option.")
    endif()

elseif(BLAS_OPTION STREQUAL "auto")
    message(STATUS "`Auto` BLAS selection enabled.")
    
    if(APPLE)
        find_library(ACCELERATE_FRAMEWORK Accelerate)
        if(ACCELERATE_FRAMEWORK)
            message(STATUS "Using Apple Accelerate framework (BLAS/LAPACK).")
            set(BLAS_LIBRARIES ${ACCELERATE_FRAMEWORK})
            set(BLAS_FOUND TRUE)
        endif()
    endif()
    
    if(NOT BLAS_FOUND)
        foreach(lib IN ITEMS blas openblas)
            find_package(PkgConfig QUIET)
            if(PkgConfig_FOUND)
                pkg_check_modules(BLAS_LIB ${lib})
            endif()
            
            if(BLAS_LIB_FOUND)
                message(STATUS "Detected BLAS library: ${lib}")
                set(BLAS_LIBRARIES ${BLAS_LIB_LIBRARIES})
                set(BLAS_FOUND TRUE)
                break()
            else()
                find_library(BLAS_LIB_PATH ${lib})
                if(BLAS_LIB_PATH)
                    message(STATUS "Detected BLAS library: ${lib}")
                    set(BLAS_LIBRARIES ${BLAS_LIB_PATH})
                    set(BLAS_FOUND TRUE)
                    break()
                endif()
            endif()
        endforeach()
    endif()
    
    if(NOT BLAS_FOUND)
        message(WARNING "No BLAS library detected. Falling back to reference BLAS.")
        set(BLAS_SOURCE ${REF_BLAS_SOURCE})
    endif()

else()
    message(FATAL_ERROR "Invalid BLAS option: ${BLAS_OPTION}")
endif()

# ODRPACK source files
set(LINPACK_SRC src/linpack.f)
set(ODRPACK_SRC
    src/blas_interfaces.f90
    src/odrpack.f90
    src/odrpack_kinds.f90
    src/odrpack_core.f90
    src/odrpack_reports.f90
    src/odrpack_capi.f90
)

list(PREPEND ODRPACK_SRC ${LINPACK_SRC})
list(APPEND ODRPACK_SRC ${BLAS_SOURCE})

# Create static or shared library
if(BUILD_SHARED)
   add_library(odrpack95 SHARED ${ODRPACK_SRC})
else()   
   add_library(odrpack95 STATIC ${ODRPACK_SRC})
endif()

# Add GFORTRAN compiler-specific flags
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    message(STATUS "Adding GNU Fortran-specific flags to odrpack95.")
    target_compile_options(odrpack95 PUBLIC 
        -Wno-compare-reals
        -Wno-unused-dummy-argument
    )
endif()

target_link_libraries(odrpack95 PRIVATE ${BLAS_LIBRARIES})

# Export only the public symbols of a shared library, so that the vendored BLAS routines do
# not leak into the symbol namespace of a host process. On Windows, a module definition file
# does the same.
if(BUILD_SHARED)
    set(EXPORT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/export)
    if(CMAKE_SYSTEM_NAME MATCHES "Linux|FreeBSD|NetBSD|OpenBSD|DragonFly")
        target_link_options(odrpack95 PRIVATE -Wl,--version-script=${EXPORT_DIR}/odrpack95.map)
        set_target_properties(odrpack95 PROPERTIES LINK_DEPENDS ${EXPORT_DIR}/odrpack95.map)
    elseif(APPLE)
        target_link_options(odrpack95 PRIVATE -Wl,-exported_symbols_list,${EXPORT_DIR}/odrpack95.exports)
        set_target_properties(odrpack95 PROPERTIES LINK_DEPENDS ${EXPORT_DIR}/odrpack95.exports)
    elseif(WIN32)
        # The names of the module procedures depend on the compiler
        if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
            target_sources(odrpack95 PRIVATE ${EXPORT_DIR}/odrpack95-flang.def)
        else()
            target_sources(odrpack95 PRIVATE ${EXPORT_DIR}/odrpack95.def)
        endif()
    endif()
endif()

# Expose the module directory to targets that link with odrpack95
set(MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set_target_properties(odrpack95 PROPERTIES Fortran_MODULE_DIRECTORY ${MODULE_DIR})
target_include_directories(odrpack95 PUBLIC ${MODULE_DIR})

# Build examples if requested
if(BUILD_EXAMPLES)
    add_subdirectory(example)
    add_subdirectory(c/example)
endif()

# Build tests if requested
if(BUILD_TESTS)
    add_subdirectory(test)
    add_subdirectory(c/test)

    # The shared library must not export anything but ODRPACK95's own symbols
    if(BUILD_SHARED AND (CMAKE_SYSTEM_NAME MATCHES "Linux|Darwin" OR WIN32))
        find_package(Python3 QUIET COMPONENTS Interpreter)
        if(WIN32)
            find_program(EXPORT_TOOL NAMES objdump x86_64-w64-mingw32-objdump)
        else()
            find_program(EXPORT_TOOL NAMES nm)
        endif()
        if(Python3_FOUND AND EXPORT_TOOL)
            add_test(NAME exports
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/export/check_exports.py
                        $<TARGET_FILE:odrpack95> ${EXPORT_TOOL})
        endif()
    endif()
endif()

# Build benchmark if requested
if(BUILD_BENCHMARK)
    add_subdirectory(benchmark)
endif()

# Install the library
include(GNUInstallDirs)
install(TARGETS odrpack95
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

# The C header and, next to it, the Fortran modules
install(FILES c/include/odrpack/odrpack.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/odrpack)
install(DIRECTORY ${MODULE_DIR}/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/odrpack
    FILES_MATCHING PATTERN "*.mod")

# The license of the vendored BLAS routines must accompany them
if(BLAS_SOURCE)
    install(FILES external/LICENSE
        DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/odrpack95
        RENAME LICENSE-BLAS)
endif()
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/odrpack95)
