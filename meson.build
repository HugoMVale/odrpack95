project(
  'odrpack95',
  ['fortran', 'c'],
  version: '3.5.1',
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
  # Meson passes `-Wall`, which flang ignores with a warning
  add_project_arguments('-Qunused-arguments', language: ['fortran'])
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

# Library
export_args = []
export_files = []
alls_deps = []
if blas_dep.found()
  alls_deps += blas_dep
endif

if get_option('build_shared')
  # Export only the public symbols, so that the vendored BLAS routines do not leak into the
  # symbol namespace of a host process, where they could replace the routines of another
  # BLAS. On Windows, a module definition file does the same.
  export_dir = meson.project_source_root() / 'export'
  if os in ['linux', 'freebsd', 'netbsd', 'openbsd', 'dragonfly']
    export_args = ['-Wl,--version-script=' + export_dir / 'odrpack95.map']
    export_files = files('export/odrpack95.map')
  elif os == 'darwin'
    export_args = ['-Wl,-exported_symbols_list,' + export_dir / 'odrpack95.exports']
    export_files = files('export/odrpack95.exports')
  endif

  # The names of the module procedures depend on the compiler
  def_file = fc.get_id() == 'llvm-flang' ? 'export/odrpack95-flang.def' : 'export/odrpack95.def'

  odrpack_lib = shared_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps,
    link_args: export_args,
    # Only used on Windows; ignored by the other linkers
    vs_module_defs: def_file,
    link_depends: export_files,
    install: true
  )
else
  odrpack_lib = static_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps,
    install: not meson.is_subproject()
  )
endif

incdir = include_directories('c/include')

# Files needed to use the installed library: the C header and, next to it, the Fortran modules.
# They are not installed with another project, whose packages should only contain its own files.
if not meson.is_subproject()
  install_headers('c/include/odrpack/odrpack.h', subdir: 'odrpack')
  python_install = find_program('python3', 'python', required: false)
  if python_install.found()
    meson.add_install_script(
      python_install,
      files('scripts/install_modules.py'),
      odrpack_lib.full_path() + '.p',
      get_option('includedir') / 'odrpack',
    )
  else
    warning('Python not found: the Fortran module files will not be installed.')
  endif
endif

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
