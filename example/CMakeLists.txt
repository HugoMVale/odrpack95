set(examples 1 2 3 4 5)

get_filename_component(PROJECT_SOURCE_DIR_ABS "${CMAKE_SOURCE_DIR}" ABSOLUTE)

foreach(example IN LISTS examples)
    set(exename "example${example}")
    set(sourcefile "example${example}.f90")

    add_executable(${exename} ${sourcefile})
    target_link_libraries(${exename} PRIVATE odrpack95)

    # The examples read and write files in `./example`, relative to the working directory.
    # Work on copies, to keep the tracked reports untouched.
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/data${example}.dat)
        configure_file(data${example}.dat data${example}.dat COPYONLY)
    endif()
    add_test(NAME example${example} COMMAND ${exename})
    set_tests_properties(example${example} PROPERTIES WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
endforeach()
