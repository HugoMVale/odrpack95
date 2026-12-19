"""Install the Fortran module files of the library.

Usage: install_modules.py <directory_of_modules> <include_dir>

Meson does not install the `.mod` files, without which the library cannot be used from
Fortran. `include_dir` is relative to the installation prefix, or absolute.
"""

import os
import shutil
import sys
from pathlib import Path


def main() -> int:
    source = Path(sys.argv[1])
    include_dir = Path(sys.argv[2])

    # Set by Meson; it includes the prefix and any DESTDIR
    prefix = Path(os.environ["MESON_INSTALL_DESTDIR_PREFIX"])
    if include_dir.is_absolute():
        destdir = os.environ.get("DESTDIR")
        destination = Path(destdir + str(include_dir)) if destdir else include_dir
    else:
        destination = prefix / include_dir

    modules = sorted(source.glob("*.mod"))
    if not modules:
        print(f"No module files found in {source}", file=sys.stderr)
        return 1

    destination.mkdir(parents=True, exist_ok=True)
    for module in modules:
        shutil.copy2(module, destination / module.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
