fs = import('fs')
examples = ['1', '2', '3', '4', '5']

foreach example : examples
    exe = executable(
      'example@0@'.format(example),
      sources: files('example@0@.f90'.format(example.underscorify())),
      link_with: odrpack_lib,
    )
    # The examples read and write files in `./example`, relative to the working directory.
    # Work on copies, to keep the tracked reports untouched.
    if fs.exists('data@0@.dat'.format(example))
      configure_file(input: 'data@0@.dat'.format(example), output: 'data@0@.dat'.format(example), copy: true)
    endif
    if use_valgrind
      test(
        'example@0@'.format(example),
        valgrind,
        args: valgrind_args_noleak + [exe],
        workdir: meson.project_build_root(),
        suite: 'examples',
      )
    else
      test(
        'example@0@'.format(example),
        exe,
        workdir: meson.project_build_root(),
        suite: 'examples',
      )
    endif
endforeach
