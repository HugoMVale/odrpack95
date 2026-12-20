tests = [
  'stop_message',
  'stop_message_threads',
  'solution',
  'workspace',
  'files',
]

# Windows threads are part of the system libraries
thread_dep = host_machine.system() == 'windows' ? [] : dependency('threads')

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.c'.format(t.underscorify())),
    link_with: odrpack_lib,
    link_args: host_machine.system() == 'windows' ? [] : ['-lm'],
    link_language: 'fortran',
    dependencies: thread_dep,
  )
  if use_valgrind
    test('c_' + t, valgrind, args: valgrind_args + [exe], suite: 'unit')
  else
    test('c_' + t, exe, suite: 'unit')
  endif
endforeach