project(
  'odrpack95',
  ['fortran', 'c'],
  version: '3.3.0',
  meson_version: '>=1.1',
  license: 'MIT',
  default_options: [
  'buildtype=release',
  'fortran_std=none'
  ],
)

cc = meson.get_compiler('c')
fc = meson.get_compiler('fortran')
os = host_machine.system()

# Compiler flags
if fc.get_id() == 'gcc'
  add_project_arguments('-Wno-compare-reals', '-Wno-unused-dummy-argument', language: ['fortran'])
elif fc.get_id() == 'llvm-flang'
  add_project_arguments('', language: ['fortran'])
else
  warning('Compiler is @0@. If the build fails, try using the GCC compiler.'.format(fc.get_id()))
endif

# BLAS
blas_option = get_option('blas_option')
blas_dep = disabler()
blas_source = files()
ref_blas_sources = files(
  'external/blas/dasum.f',
  'external/blas/daxpy.f',
  'external/blas/dcopy.f',
  'external/blas/ddot.f',
  'external/blas/dnrm2.f90',
  'external/blas/drot.f',
  'external/blas/drotg.f90',
  'external/blas/dscal.f',
  'external/blas/dswap.f',
  'external/blas/idamax.f',
)

if blas_option == 'refblas'
  message('`Reference BLAS` selected.')
  blas_source = ref_blas_sources

elif blas_option == 'openblas'
  message('`OpenBLAS` selected.')
  blas_dep = dependency('openblas', required: false)
  if not blas_dep.found()
    blas_dep = fc.find_library('openblas', required: false)
  endif
  if not blas_dep.found()
    error('OpenBLAS library not found. Install OpenBLAS or select another BLAS option.')
  endif

elif blas_option == 'auto'
  message('`Auto` BLAS selection enabled.')
  
  if os == 'darwin'
    blas_dep = dependency('appleframeworks', modules: ['Accelerate'], required: false)
    if blas_dep.found()
      message('Using Apple Accelerate framework (BLAS/LAPACK).')
    endif
  endif
  
  if not blas_dep.found()
    foreach lib : ['blas', 'openblas']
      blas_dep = dependency(lib, required: false)
      if not blas_dep.found()
        blas_dep = fc.find_library(lib, required: false)
      endif
      if blas_dep.found()
        message('Detected BLAS library: @0@'.format(lib))
        break
      endif
    endforeach
  endif

  if not blas_dep.found()
    warning('No BLAS library detected. Falling back to reference BLAS.')
    blas_source = ref_blas_sources
  endif

else
  error('Invalid BLAS option: @0@'.format(blas_option))
endif

# Sources
linpack_source = files('src/linpack.f')
odrpack_source = files(
  'src/blas_interfaces.f90',
  'src/odrpack.f90',
  'src/odrpack_kinds.f90',
  'src/odrpack_core.f90',
  'src/odrpack_reports.f90',
  'src/odrpack_capi.f90'
)

all_sources = linpack_source + odrpack_source + blas_source

# The license of the vendored BLAS routines must accompany them
if blas_source.length() > 0
  install_data(
    'external/LICENSE',
    install_dir: get_option('datadir') / 'licenses' / 'odrpack95',
    rename: 'LICENSE-BLAS',
  )
endif
install_data('LICENSE', install_dir: get_option('datadir') / 'licenses' / 'odrpack95')

# Windows exports every symbol of a DLL, unless told otherwise. The vendored BLAS routines
# are built as a separate static library, whose symbols the linker keeps private. The same is
# done for LINPACK, because PE linkers have no equivalent of a version script.
export_args = []
export_files = []
ref_blas_link = []
if get_option('build_shared') and os == 'windows'
  ref_blas_link += static_library('odrpack95_linpack', linpack_source)
  export_args = ['-Wl,--exclude-libs,ALL']
  if blas_source.length() > 0
    ref_blas_link += static_library('odrpack95_refblas', blas_source)
  endif
  all_sources = odrpack_source
endif

# Library
alls_deps = []
if blas_dep.found()
  alls_deps += blas_dep
endif

if get_option('build_shared')
  # Export only the public symbols, so that the vendored BLAS routines do not leak into the
  # symbol namespace of a host process, where they could replace the routines of another
  # BLAS. Windows is handled above.
  export_dir = meson.project_source_root() / 'export'
  if os in ['linux', 'freebsd', 'netbsd', 'openbsd', 'dragonfly']
    export_args = ['-Wl,--version-script=' + export_dir / 'odrpack95.map']
    export_files = files('export/odrpack95.map')
  elif os == 'darwin'
    export_args = ['-Wl,-exported_symbols_list,' + export_dir / 'odrpack95.exports']
    export_files = files('export/odrpack95.exports')
  endif

  odrpack_lib = shared_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps,
    link_args: export_args,
    link_with: ref_blas_link,
    link_depends: export_files,
    install: true
  )
else
  odrpack_lib = static_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps
  )
endif

incdir = include_directories('c/include')
odrpack_dep = declare_dependency(
  include_directories: [incdir],
  link_with: [odrpack_lib]
)

# Valgrind: wrap the tests and examples. Leaks are only checked where no allocatable variable
# of a Fortran main program is involved, because gfortran does not free them at exit.
valgrind = find_program('valgrind', required: get_option('valgrind_tests'))
use_valgrind = get_option('valgrind_tests') and valgrind.found()
valgrind_args = [
  '--error-exitcode=1', '--quiet', '--leak-check=full',
  '--show-leak-kinds=definite,indirect', '--errors-for-leak-kinds=definite,indirect',
]
valgrind_args_noleak = ['--error-exitcode=1', '--quiet', '--leak-check=no']

# Examples
if get_option('build_examples')
  subdir('example')
  subdir('c/example')
endif

# Tests
if get_option('build_tests')
  subdir('test')
  subdir('c/test')

  # The shared library must not export anything but ODRPACK95's own symbols
  python = find_program('python3', 'python', required: false)
  nm = find_program('nm', required: false)
  objdump = find_program('objdump', 'x86_64-w64-mingw32-objdump', required: false)
  export_tool = os == 'windows' ? objdump : nm
  if get_option('build_shared') and python.found() and export_tool.found() and os in ['linux', 'darwin', 'windows']
    test(
      'exports',
      python,
      args: [files('export/check_exports.py'), odrpack_lib, export_tool.full_path()],
      suite: 'unit',
    )
  endif
endif

# Benchmark
if get_option('build_benchmark')
  subdir('benchmark')
endif
