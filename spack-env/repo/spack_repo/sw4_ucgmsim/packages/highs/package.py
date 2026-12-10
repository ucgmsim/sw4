# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)
"""HiGHS, the linear programming solver behind SW4's minimax Q(f) attenuation fit.

The pinned builtin recipes (spack-packages 119680ae) have no ``highs``
package, so this repo carries one. Only the C++ library is built: no
executables, examples, tests or zlib (the MPS/LP file readers SW4 does not use).
"""

from spack_repo.builtin.build_systems.cmake import CMakePackage

from spack.package import *


class Highs(CMakePackage):
    """HiGHS: high performance software for linear optimization."""

    homepage = "https://highs.dev"
    url = "https://github.com/ERGO-Code/HiGHS/archive/refs/tags/v1.16.1.tar.gz"
    git = "https://github.com/ERGO-Code/HiGHS.git"

    license("MIT")

    # keep in step with .github/ci/install-highs.sh (the CI build)
    version("1.16.1", sha256="91c2c1ff3e062590f37fbc3e8f37d4107bae6e663fab63e1093bb3d209266a3b")

    variant("shared", default=True, description="Build shared libraries")

    depends_on("c", type="build")
    depends_on("cxx", type="build")
    depends_on("cmake@3.15:", type="build")

    def patch(self):
        # With icpx (IntelLLVM) HiGHS requires the IntelSYCL package, which it
        # never uses. IntelSYCLConfig looks for SYCL beside the compiler it is
        # given, here Spack's wrapper, so the configure fails ("Could NOT find
        # IntelSYCL", MN5, 2026-12-10). The -fp-model=precise HiGHS sets in the
        # same block, which HighsCDouble needs, stays.
        filter_file(r"^\s*find_package\(IntelSYCL REQUIRED\)\s*$", "", "CMakeLists.txt")

    def cmake_args(self):
        return [
            self.define_from_variant("BUILD_SHARED_LIBS", "shared"),
            self.define("BUILD_CXX_EXE", False),
            self.define("BUILD_EXAMPLES", False),
            self.define("BUILD_TESTING", False),
            self.define("ZLIB", False),
        ]
