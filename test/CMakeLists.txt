set(tests
    rank_selection
    checked_jacobian
    bounds
    stop_message
    core
    derivative_check
)

# These tests pass the unit number of an open file to the library. With Flang on Windows, the
# runtime is linked statically into both the program and the DLL, so units cannot be shared.
if(NOT (BUILD_SHARED AND WIN32 AND CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang"))
    list(APPEND tests
        error_detection
        solution
        abnormal_stop
        scaling
        options
    )
endif()

get_filename_component(PROJECT_SOURCE_DIR_ABS "${CMAKE_SOURCE_DIR}" ABSOLUTE)

# Helpers shared by the tests
add_library(test_utils STATIC test_utils.f90)
target_link_libraries(test_utils PUBLIC odrpack95)

foreach(t IN LISTS tests)
    set(testname "test-${t}")
    set(sourcefile "test_${t}.f90")

    add_executable(${testname} ${sourcefile})
    target_link_libraries(${testname} PRIVATE test_utils)

    add_test(NAME ${t} COMMAND ${testname})

    set_tests_properties(${t} PROPERTIES
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR_ABS}"
    )
endforeach()
