tests = [
  'stop_message',
  'stop_message_threads',
  'solution',
  'workspace',
  'files',
]

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.c'.format(t.underscorify())),
    link_with: odrpack_lib,
    link_args: host_machine.system() == 'windows' ? [] : ['-lm', '-pthread'],
    link_language: 'fortran',
  )
  if use_valgrind
    test('c_' + t, valgrind, args: valgrind_args + [exe], suite: 'unit')
  else
    test('c_' + t, exe, suite: 'unit')
  endif
endforeach