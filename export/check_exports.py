#!/usr/bin/env python3
"""Check that a shared library exports only ODRPACK95 symbols, and every function of the C API.

Usage: check_exports.py LIBRARY TOOL, where TOOL is `nm` (Linux and macOS) or `objdump`
(Windows).
"""

import platform
import re
import subprocess
import sys
from pathlib import Path

HEADER = Path(__file__).resolve().parent.parent / "c" / "include" / "odrpack" / "odrpack.h"

# Fortran module procedures as mangled by gfortran and flang. The Mach-O prefix adds one
# underscore.
PREFIXES = ("__odrpack", "_QModrpack", "___odrpack", "__QModrpack")
# Linker-generated symbols that are not part of the library's own code
IGNORED = {"_init", "_fini", "_edata", "_end", "__bss_start", "_bss_start"}
# Compiler runtime (libgcc) linked into the library on macOS: emulated TLS and nested-function
# trampolines. They are not BLAS routines and cannot replace any. The same goes for the
# import-library stubs that MinGW adds when linking against a DLL (e.g. OpenBLAS).
IGNORED_PREFIXES = ("___emutls_", "___gcc_", "__IMPORT_DESCRIPTOR_", "__NULL_IMPORT_DESCRIPTOR")


def exported_names(library: str, tool: str) -> list[str] | None:
    """Names of the symbols exported by `library`, or None if the tool failed."""
    if platform.system() == "Windows":
        command = [tool, "-p", library]
    elif platform.system() == "Darwin":
        command = [tool, "-gU", library]
    else:
        command = [tool, "-D", "--defined-only", library]
    print("Running:", " ".join(command))
    try:
        run = subprocess.run(command, capture_output=True, text=True)
    except OSError as error:
        print(f"Cannot run {tool}: {error}")
        return None
    if run.returncode != 0:
        print(f"{tool} failed with exit status {run.returncode}:\n{run.stderr}{run.stdout}")
        return None
    if platform.system() == "Windows":
        # Name table of the export directory: `[ 0] +base[ 1]  0000 name`
        table = run.stdout.partition("[Ordinal/Name Pointer] Table")[2]
        return re.findall(r"^\s*\[\s*\d+\]\s+\+base\[\s*\d+\]\s+[0-9a-fA-F]+\s+(\S+)",
                          table, re.MULTILINE)
    return [line.split()[-1] for line in run.stdout.splitlines() if line.strip()]


def declared_c_api() -> set[str]:
    """Names of the functions declared in the public C header."""
    text = HEADER.read_text(encoding="utf-8")
    return set(re.findall(r"^ODRPACK_EXTERN\b[^;(]*?\b(\w+)\s*\(", text, re.MULTILINE))


def main(library: str, tool: str) -> int:
    names = exported_names(library, tool)
    if names is None:
        return 1
    required = declared_c_api()
    if not required:
        print(f"No C API functions found in {HEADER}")
        return 1
    # Mach-O prefixes every C symbol with an underscore
    offset = 1 if platform.system() == "Darwin" else 0
    c_names = {n[offset:] for n in names}
    missing = required - c_names
    if missing:
        print(f"{library} does not export {len(missing)} functions of the C API:")
        for n in sorted(missing):
            print("  " + n)
        return 1
    print(f"{len(names)} symbols exported; the first ones are:")
    for name in names[:10]:
        print("  " + name)

    leaked = [n for n in names
              if not n.startswith(PREFIXES + IGNORED_PREFIXES)
              and n[offset:] not in required and n not in IGNORED]
    if not any(n.startswith(PREFIXES) for n in names):
        print(f"{library} exports no ODRPACK95 module symbols at all")
        return 1
    if leaked:
        print(f"{library} exports {len(leaked)} unexpected symbols:")
        for n in sorted(leaked):
            print("  " + n)
        return 1
    print(f"{library} exports {len(names)} symbols, none of them from BLAS or LINPACK")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
