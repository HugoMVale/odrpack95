if(NOT WIN32)
    find_package(Threads REQUIRED)
    link_libraries(Threads::Threads)
endif()

set(tests
    stop_message
    stop_message_threads
    solution
    workspace
    files
)

get_filename_component(PROJECT_SOURCE_DIR_ABS "${CMAKE_SOURCE_DIR}" ABSOLUTE)

foreach(t IN LISTS tests)
    set(testname "test-c-${t}")
    set(sourcefile "test_${t}.c")

    add_executable(${testname} ${sourcefile})
    target_link_libraries(${testname} PRIVATE odrpack95)
    set_target_properties(${testname} PROPERTIES LINKER_LANGUAGE Fortran)

    add_test(NAME c_${t} COMMAND ${testname})

    set_tests_properties(c_${t} PROPERTIES
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR_ABS}"
    )
endforeach()
