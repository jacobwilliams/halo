"""Build and run the HALO GUI (the fpm package in gui/).

Run inside the pixi environment, from anywhere, e.g.:

    pixi run gui-build                         (= python tools/fpm_gui.py build)
    pixi run gui                               (= python tools/fpm_gui.py run)
    pixi run gui -- examples/example.json --run
    python tools/fpm_gui.py run [--] [halo_gui arguments...]

The solver itself (the halo root package) does not need any of this: it builds
and runs with plain fpm (see the README). The GUI is a separate package so that
the solver doesn't depend on Qt or Vulkan.

vkframes and qt-fortran each have a C++ layer that fpm compiles (VulkanSceneGraph
and Qt). Their own helper scripts supply the compiler and flags through fpm's
environment variables (FPM_CXX, FPM_CXXFLAGS, FPM_LDFLAGS):

  * vkframes' tools/fpm_vsg.py: VSG's flags, the compiled shaders, and
    VKFRAMES_DATA_PATH (its star catalog and textures);
  * qt-fortran's tools/fpm_qt.py: Qt's flags (it keeps the ones already set),
    and runs fpm.

Both are in gui/build/dependencies (fetched by `fpm update` if missing).

The GUI is built with the release profile and OpenMP, as in run.sh (without
qr_mumps); extra fpm flags can be given in HALO_FPM_FLAGS. It is run with
`--dir <halo root>`, since the config files' paths (data/, kernel/, ...) are
relative to it.
"""

import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # halo
GUI = os.path.join(ROOT, "gui")                                       # the GUI package
DEPS = os.path.join(GUI, "build", "dependencies")
WINDOWS = os.name == "nt"


def fpm_qt(env, command, extra):
    """Run fpm in the GUI package through qt-fortran's fpm_qt.py (which adds Qt's
    settings, and on Windows puts the DLLs' folders on PATH for `run`)."""
    # (-D_WIN32: conda-forge's MinGW gfortran does not predefine it; halo_gui.F90 uses it)
    fflags = "-fopenmp" + (" -D_WIN32" if WINDOWS else "")
    flags = ["--profile", "release", "--flag", (fflags + " " + os.environ.get("HALO_FPM_FLAGS", "")).strip()]
    qt_tool = os.path.join(DEPS, "qt-fortran", "tools", "fpm_qt.py")
    return subprocess.call([sys.executable, qt_tool, command, *flags, *extra], env=env, cwd=GUI)


def _remove_readonly(func, path, exc):
    """shutil.rmtree's error handler: on Windows, read-only files (git's objects)
    can't be deleted, so make them writable and try again."""
    import stat
    os.chmod(path, stat.S_IWRITE)
    func(path)


def update_changed_solver_dependencies():
    """If a git tag of one of the solver's dependencies (halo's fpm.toml) is not the one
    the GUI package fetched (gui/build/cache.toml), fetch it again. fpm doesn't do this
    by itself for the dependencies of a path dependency, not even with `fpm update`
    (it keeps the old checkout). So the old copy is removed, the cache is set aside,
    and `fpm update` fetches the new one (the other dependencies are reused)."""
    try:
        import tomllib
    except ImportError:                           # (Python < 3.11: not checked)
        return
    cache_file = os.path.join(GUI, "build", "cache.toml")
    if not os.path.isfile(cache_file):
        return
    with open(os.path.join(ROOT, "fpm.toml"), "rb") as f:
        wanted = tomllib.load(f).get("dependencies", {})
    with open(cache_file, "rb") as f:
        cache = tomllib.load(f)
    changed = [name for name, spec in wanted.items()
               if isinstance(spec, dict) and "tag" in spec and name in cache
               and cache[name].get("obj") != spec["tag"]]
    if not changed:
        return
    for name in changed:
        print(f"fpm_gui: {name}: fetching tag {wanted[name]['tag']} (was {cache[name].get('obj')})")
        path = os.path.realpath(os.path.join(GUI, cache[name].get("proj-dir", "")))
        if os.path.dirname(path) == os.path.realpath(DEPS) and os.path.isdir(path):
            shutil.rmtree(path, onexc=_remove_readonly)
    os.replace(cache_file, cache_file + ".old")
    subprocess.check_call(["fpm", "update"], cwd=GUI)

def blas_import_libs(bin_dir):
    """Windows: MinGW import libraries for conda-forge's BLAS and LAPACK DLLs, in
    gui/build/winlibs (made when missing or older than the DLL); returns that directory.

    The env has the DLLs only (libblas.dll, liblapack.dll in Library/bin), and with
    MKL their exports are all forwarders to mkl_rt. Linked directly, ld cannot make
    import thunks for forwarders, so it auto-imports the functions (patched at load
    time with 32-bit offsets), and the program fails to start ("32 bit pseudo
    relocation ... out of range") when ASLR loads MKL more than 2 GB from it. An
    import library (from the DLL's export names, with dlltool) gives proper thunks.
    """
    import re
    out_dir = os.path.join(GUI, "build", "winlibs")
    os.makedirs(out_dir, exist_ok=True)
    for name in ("blas", "lapack"):
        dll = os.path.join(bin_dir, f"lib{name}.dll")
        implib = os.path.join(out_dir, f"lib{name}.dll.a")
        if os.path.exists(implib) and os.path.getmtime(implib) >= os.path.getmtime(dll):
            continue
        dump = subprocess.run(["x86_64-w64-mingw32-objdump", "-p", dll],
                              capture_output=True, text=True, check=True).stdout
        table = dump.split("[Ordinal/Name Pointer] Table", 1)[1]
        names = re.findall(r"^\s*\[\s*\d+\]\s+\+base\[\s*\d+\]\s+[0-9a-fA-F]+\s+(\S+)\s*$", table, re.M)
        if not names:
            sys.exit(f"fpm_gui: no exports found in {dll}")
        def_file = os.path.join(out_dir, f"lib{name}.def")
        with open(def_file, "w") as f:
            f.write(f"LIBRARY lib{name}.dll\nEXPORTS\n" + "".join(n + "\n" for n in names))
        subprocess.check_call(["x86_64-w64-mingw32-dlltool", "-d", def_file, "-l", implib])
        print(f"+ {implib} ({len(names)} exports)", flush=True)
    return out_dir


def main(argv):
    if not argv or argv[0] not in ("build", "run"):
        sys.exit(__doc__)
    update_changed_solver_dependencies()
    if not (os.path.isdir(os.path.join(DEPS, "vkframes")) and os.path.isdir(os.path.join(DEPS, "qt-fortran"))):
        subprocess.check_call(["fpm", "update"], cwd=GUI)

    os.chdir(GUI)                                 # (fpm_vsg: the project's build dir is ./build)
    sys.path.insert(0, os.path.join(DEPS, "vkframes", "tools"))
    import fpm_vsg  # noqa: E402  (vkframes' build settings)

    env_settings, dll_dir = fpm_vsg.settings()
    env = dict(os.environ, **env_settings)
    if dll_dir:                                   # Windows: vkframes' DLL
        env["PATH"] = dll_dir + os.pathsep + env.get("PATH", "")

    if WINDOWS:
        lib_dir = blas_import_libs(os.path.join(fpm_vsg.prefix(), "bin")).replace("\\", "/")
        env["FPM_LDFLAGS"] = f"{env.get('FPM_LDFLAGS', '')} -L{lib_dir}".strip()
        # fpm's parallel (OpenMP) compilation sometimes crashes on Windows: build serially
        build_env = dict(env, OMP_NUM_THREADS="1")
    else:
        build_env = env

    if argv[0] == "build":
        return fpm_qt(build_env, "build", argv[1:])

    # run [--] [args...]  (pixi drops the --): run from the halo root (--dir)
    args = argv[1:]
    if args and args[0] == "--":
        args = args[1:]
    if WINDOWS:                                   # (build first, serially; see above)
        status = fpm_qt(build_env, "build", [])
        if status:
            return status
    return fpm_qt(env, "run", ["halo_gui", "--", "--dir", ROOT, *args])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
