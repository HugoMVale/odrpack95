tests = [
  'error_detection',
  'solution',
  'rank_selection',
  'checked_jacobian',
  'bounds',
  'abnormal_stop',
  'scaling',
]

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.f90'.format(t.underscorify())),
    link_with: odrpack_lib,
  )
  if use_valgrind
    test(t, valgrind, args: valgrind_args + [exe], suite: 'unit')
  else
    test(t, exe, suite: 'unit')
  endif
endforeach
