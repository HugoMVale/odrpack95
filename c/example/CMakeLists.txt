set(examples 3 5)

get_filename_component(PROJECT_SOURCE_DIR_ABS "${CMAKE_SOURCE_DIR}" ABSOLUTE)

foreach(example IN LISTS examples)
    set(exename "example${example}c")
    set(sourcefile "example${example}.c")

    add_executable(${exename} ${sourcefile})
    target_link_libraries(${exename} PRIVATE odrpack95)
    set_target_properties(${exename} PROPERTIES LINKER_LANGUAGE Fortran)

    # Same working directory as the Fortran examples, whose copies of the data files it uses
    add_test(NAME c_example${example} COMMAND ${exename})
    set_tests_properties(c_example${example} PROPERTIES WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
endforeach()
