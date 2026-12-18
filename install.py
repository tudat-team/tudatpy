from pathlib import Path
import sys
import os
import argparse
import subprocess
import sysconfig


class InstallParser(argparse.ArgumentParser):

    def __init__(self) -> None:

        super().__init__(
            prog="install.py",
            usage="Install tudat and tudatpy in the active conda environment.",
        )

        self.add_argument(
            "-e",
            dest="editable",
            action="store_true",
            help=(
                "Install using links to the source checkout. Changes or branch switches "
                "in this checkout immediately affect the installed Python package. "
                "Run again to add links for newly introduced files."
            ),
        )

        self.add_argument(
            "--build-dir",
            metavar="<path>",
            type=str,
            default="build",
            help="Build directory",
        )

        self.add_argument(
            "--skip-tudat",
            dest="install_tudat",
            action="store_false",
            help="Skip installation of tudat",
        )

        self.add_argument(
            "--skip-tudatpy",
            dest="install_tudatpy",
            action="store_false",
            help="Skip installation of tudatpy",
        )

        return None


class Installer:

    def __init__(self) -> None:

        self.args = InstallParser().parse_args()

        # Resolve build directory
        self.build_dir = Path(self.args.build_dir)
        if not self.build_dir.exists():
            raise FileNotFoundError(f"Build directory {self.build_dir} does not exist.")

        # Resolve base directories for tudat and tudatpy
        self.base_tudat = Path(__file__).parent
        if not self.base_tudat.exists():
            raise FileNotFoundError(f"Directory {self.base_tudat} does not exist.")
        self.base_tudatpy = self.base_tudat
        if not self.base_tudatpy.exists():
            raise FileNotFoundError(f"Directory {self.base_tudatpy} does not exist.")

        # Resolve conda prefix
        self.conda_prefix = Path(os.environ["CONDA_PREFIX"])
        if not self.conda_prefix.exists():
            raise FileNotFoundError(f"Conda prefix {self.conda_prefix} does not exist.")

        # Resolve pylib destination directory
        self.pylib_dir = Path(sysconfig.get_path("purelib"))
        if not self.pylib_dir.exists():
            raise FileNotFoundError(f"Python library directory {self.pylib_dir} does not exist.")

        # Resolve path to stubs directory
        self.stubs_dir = self.build_dir / "tudatpy-stubs"

        # Define path to installation manifest
        self.manifest_dir = self.build_dir / "manifests"
        self.manifest_dir.mkdir(parents=True, exist_ok=True)
        self.manifest = self.manifest_dir / f"{self.conda_prefix.name}.txt"

        # Backwards compatibility: Check if the old manifest exists
        old_manifest = self.build_dir / "custom-manifest.txt"
        if old_manifest.exists():
            print(
                "IMPORTANT WARNING:\n"
                "The installation manifest from an older version of this script"
                " was found.\nThis probably means that you installed tudatpy "
                "using an older version of\nthis script, and you did not "
                "uninstall it before updating tudat-bundle.\n\n"
                "Please, have a look at this document before proceeding:\n"
                "https://github.com/tudat-team/tudat-bundle/wiki/backwards-compatibility"
            )
            exit(0)

        self.previous_manifest = []
        if self.manifest.exists():
            if not self.args.editable:
                raise RuntimeError("Delete current manifest before installation")

            if self.args.install_tudatpy:
                init_link = self.pylib_dir / "tudatpy/__init__.py"
                source_init = self.base_tudatpy / "src/tudatpy/__init__.py"
                if not init_link.is_symlink() or init_link.resolve() != source_init.resolve():
                    raise RuntimeError(
                        "The existing tudatpy installation is not editable from this checkout. "
                        "Uninstall it before installing from a different checkout."
                    )

            for line in self.manifest.read_text().splitlines():
                code, path = line.split(" ", 1)
                if code not in ("000", "999"):
                    raise ValueError(f"Unknown installation manifest code: {code}")
                self.previous_manifest.append((code, Path(path)))

        self.directories = []
        self.manifest_list = []

        return None

    def link_single(self, src: Path, dst: Path) -> None:

        # Create symbolic link
        if dst.exists() or dst.is_symlink():
            print(f"Already installed: {dst}")
            return None

        # Ensure that source file exists
        src = src.absolute()
        if not src.exists():
            print(f"Skipping {src} because it does not exist")
            return None

        dst.symlink_to(src, target_is_directory=src.is_dir())

        # Update manifest list
        self.manifest_list.append(str(dst))

        return None

    def link_content(
        self,
        src_dir: Path,
        dst_dir: Path,
        extensions: str | list[str],
        _skip: list[str] | None = None,
        recursive: bool = False,
    ) -> None:

        # Get list of files to skip
        skip = _skip if _skip is not None else []

        # Turn extension into list if needed
        if isinstance(extensions, str):
            extensions = [extensions]
        assert isinstance(extensions, list)

        for ext in extensions:

            if recursive:
                pool = src_dir.rglob(f"*{ext}")
            else:
                pool = src_dir.glob(f"*{ext}")

            for src_file in pool:

                skip_flag = False
                for skip_item in skip:
                    if skip_item in str(src_file):
                        skip_flag = True
                        break
                if skip_flag:
                    continue

                # File to be created
                dst_file = dst_dir / src_file.relative_to(src_dir)

                # Create directory if it does not exist
                if not dst_file.parent.exists():

                    # Find the first directory that does not exist
                    base_dir = dst_file.parent
                    while not base_dir.parent.exists():
                        base_dir = base_dir.parent

                    # Figure out if it should be added to list of directories
                    is_subdir = False
                    for directory in self.directories:
                        if directory in base_dir.parents:
                            is_subdir = True
                            break

                    # If not a subdirectory of a created directory, add to list
                    if not is_subdir:
                        self.directories.append(base_dir)

                    # Create the original parent directory
                    dst_file.parent.mkdir(parents=True, exist_ok=False)

                # Create symbolic link
                self.link_single(src_file, dst_file)

        return None

    def editable_install(self) -> None:

        if self.args.install_tudat:

            # Install tudat static libraries
            if sys.platform == "win32":
                # Multi-config generators put libraries in
                # build/lib/<build_config>; single-config generators use
                # build/lib directly.
                lib_root = self.build_dir / "lib"
                lib_dirs = [
                    lib_root / build_config
                    for build_config in [
                        "Release",
                        "Debug",
                        "RelWithDebInfo",
                        "MinSizeRel",
                    ]
                ]
                lib_dirs.append(lib_root)
                for lib_dir in lib_dirs:
                    if any(lib_dir.glob("*.a")) or any(lib_dir.glob("*.lib")):
                        self.link_content(
                            lib_dir,
                            self.conda_prefix / "lib",
                            [".a", ".lib"],
                        )
                        break
            else:
                self.link_content(
                    self.build_dir / "lib",
                    self.conda_prefix / "lib",
                    [".a", ".lib"],
                )

            # Install tudat headers
            self.link_content(
                self.build_dir / "include/tudat",
                self.conda_prefix / "include/tudat",
                [".hpp", ".h"],
            )
            self.link_content(
                self.base_tudat / "include/tudat",
                self.conda_prefix / "include/tudat",
                "",
            )

            # Install tudat CMake files
            self.link_content(
                self.build_dir,
                self.conda_prefix / "lib/cmake/tudat",
                ".cmake",
                _skip=["cmake_install.cmake", "CTestTestfile.cmake"],
            )

        if self.args.install_tudatpy:

            # Install python files of tudatpy
            self.link_content(
                self.base_tudatpy / "src/tudatpy",
                self.pylib_dir / "tudatpy",
                [".py", ".typed"],
                recursive=True,
                _skip=["__pycache__"],
            )

            self.link_single(
                self.build_dir / "src/tudatpy/_openmp_build.py",
                self.pylib_dir / "tudatpy/_openmp_build.py",
            )

            # Install kernel
            if sys.platform == "win32":
                # Support both multi-config and single-config generators.
                kernel_root = self.build_dir / "src/tudatpy"
                kernel_dirs = [
                    kernel_root / build_config
                    for build_config in [
                        "Release",
                        "Debug",
                        "RelWithDebInfo",
                        "MinSizeRel",
                    ]
                ]
                kernel_dirs.append(kernel_root)
                for kernel_dir in kernel_dirs:
                    if (kernel_dir / "kernel.pyd").is_file():
                        self.link_content(
                            kernel_dir,
                            self.pylib_dir / "tudatpy",
                            [".pyd"],
                        )
                        break
            else:
                # On Linux/macOS, kernel is in build/src/tudatpy/
                self.link_content(
                    self.build_dir / "src/tudatpy",
                    self.pylib_dir / "tudatpy",
                    [".so", ".dll", ".dylib", ".pyd"],
                )

            # Install stubs
            if self.stubs_dir.exists():
                self.link_single(
                    self.stubs_dir,
                    self.pylib_dir / "tudatpy-stubs",
                )

        # Preserve ownership from earlier installs, including existing links that
        # link_single skipped. A tracked directory already covers new files and
        # subdirectories beneath it, so it must appear only once in the manifest.
        directories = list(
            dict.fromkeys(
                [path for code, path in self.previous_manifest if code == "999"] + self.directories
            )
        )
        directories = [
            directory
            for directory in directories
            if not any(parent in directory.parents for parent in directories)
        ]
        links = list(
            dict.fromkeys(
                [path for code, path in self.previous_manifest if code == "000"]
                + [Path(item) for item in self.manifest_list]
            )
        )
        manifest_list = [
            f"000 {link}"
            for link in links
            if not any(directory in link.parents for directory in directories)
        ]
        manifest_list.extend(f"999 {directory}" for directory in directories)
        self.manifest.write_text("".join(f"{item}\n" for item in manifest_list))

        return None

    def regular_install(self) -> None:

        print("WARNING")
        print("-----------------------------------------------------")
        print("Regular installation is performed via `cmake --install`")
        print("The current version of CMake does not include an `uninstall`")
        print("command, meaning that the user is responsible for uninstalling")
        print("the package manually.")
        print("Call this script with the `-e` flag to perform an editable")
        print("installation. In this case, you will be able to use the ")
        print("`uninstall.py` script to uninstall the package.")
        print("-----------------------------------------------------")
        input_request = "Do you want to continue with the regular installation? [y/N] "
        proceed = True if input(input_request).lower() == "y" else False
        if not proceed:
            print("Installation aborted.")
            return None

        outcome = subprocess.run(
            [
                "cmake",
                "--install",
                str(self.build_dir),
            ]
        )
        if outcome.returncode != 0:
            raise RuntimeError(f"Installation failed with error code {outcome.returncode}")

        return None

    def install(self) -> None:

        if self.args.editable:
            self.editable_install()
        else:
            self.regular_install()

        return None


if __name__ == "__main__":

    Installer().install()
