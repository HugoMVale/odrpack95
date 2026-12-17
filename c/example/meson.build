examples = ['3', '5']

foreach example : examples
    exe = executable(
      'example@0@'.format(example),
      sources: files('example@0@.c'.format(example.underscorify())),
      link_with: odrpack_lib,
      link_args: host_machine.system() == 'windows' ? [] : ['-lm'],
      link_language: 'fortran',
    )
    # Same working directory as the Fortran examples, whose copies of the data files it uses
    test(
      'c_example@0@'.format(example),
      exe,
      workdir: meson.project_build_root(),
      suite: 'examples',
    )
    if use_valgrind
      test(
        'c_example@0@_valgrind'.format(example),
        valgrind,
        args: valgrind_args + [exe],
        workdir: meson.project_build_root(),
        suite: 'examples',
      )
    endif
endforeach
