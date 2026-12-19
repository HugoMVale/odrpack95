tests = [
  'rank_selection',
  'checked_jacobian',
  'bounds',
  'stop_message',
  'core',
  'derivative_check',
]

# These tests pass the unit number of an open file to the library. With Flang on Windows, the
# runtime is linked statically into both the program and the DLL, so units cannot be shared.
if not (get_option('build_shared') and os == 'windows' and fc.get_id() == 'llvm-flang')
  tests += [
    'error_detection',
    'solution',
    'abnormal_stop',
    'scaling',
    'options',
  ]
endif

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.f90'.format(t.underscorify())),
    link_with: odrpack_lib,
  )
  if use_valgrind
    test(t, valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 120)
  else
    test(t, exe, suite: 'unit')
  endif
endforeach
