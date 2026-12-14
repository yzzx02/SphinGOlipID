"""Bootstrap the unpacked Windows desktop application without installing the project."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "sphingolipid_toolkit" / "data"
CACHE = Path(os.environ.get("LOCALAPPDATA", Path.home())) / "SphinGOlipID"
R_VERSION = "4.5.2"
R_INSTALLER_SHA256 = "fcbd6436e1e3f058766354ebab2a21004fe8c21298c7c3eaf3d487e59685acf7"
REFERENCE_SHA256 = "f24cd7d01f7f6382f404cd9100b69bdfff63f54d4b690c79539bf6e1e0c20f0a"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def check_libraries(data):
    manifest = json.loads((data / "library_revision.json").read_text(encoding="utf-8"))
    files = {data / "reference_names.csv.gz": REFERENCE_SHA256}
    for mode in ("positive", "negative"):
        stem = data / "ms2" / ("sphingolipid_" + mode)
        files[stem.with_suffix(".sqlite")] = manifest[mode]["index_sha256"]
        files[stem.with_suffix(".msp.gz")] = manifest[mode]["metadata"]["source_sha256"]
    for path, expected in files.items():
        if not path.is_file() or sha256(path) != expected:
            raise RuntimeError(f"Missing or incomplete {path.name}. Download and extract the full ZIP again.")


def missing_python():
    try:
        from packaging.requirements import Requirement
    except ImportError:
        try:
            from pip._vendor.packaging.requirements import Requirement
        except ImportError:
            return ["packaging"]
    from importlib.metadata import PackageNotFoundError, version

    # lxml is required by the pyteomics XML extra, even if pyteomics itself is present.
    specs = (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines()
    missing = []
    for line in [*specs, "lxml"]:
        if not line.strip() or line.startswith("#"):
            continue
        spec = Requirement(line)
        try:
            if version(spec.name) in spec.specifier:
                continue
        except PackageNotFoundError:
            pass
        missing.append(line)
    return missing


def prepare_python():
    """Reuse the selected Python's packages, with a private overlay for missing ones."""
    missing = missing_python()
    if not missing:
        return None
    identity = hashlib.sha256(os.path.normcase(sys.executable).encode("utf-8")).hexdigest()[:12]
    env = CACHE / ("packages-" + identity)
    python = env / "Scripts" / "python.exe"
    if Path(sys.prefix) == CACHE / "python-3.13.18" or (
            Path(sys.prefix).parent == CACHE and Path(sys.prefix).name.startswith("packages-")):
        if os.environ.get("SPHINGOLIPID_PACKAGE_RETRY"):
            raise RuntimeError("Missing dependencies after installation: " + ", ".join(missing))
        print("Installing missing Python dependencies:", ", ".join(missing))
        subprocess.run([sys.executable, "-E", "-m", "pip", "install", "--disable-pip-version-check",
                        "--no-input", "--no-warn-script-location", "--only-binary=:all:",
                        "-r", str(ROOT / "requirements.txt"),
                        "lxml"], check=True)
        return subprocess.call([sys.executable, "-E", "-u", *sys.argv],
                               env=dict(os.environ, SPHINGOLIPID_PACKAGE_RETRY="1"))
    if not python.exists():
        print("Preparing a private Python environment ...")
        subprocess.run([sys.executable, "-E", "-m", "venv", "--system-site-packages", str(env)], check=True)
        # A nested venv inherits the base installation but not the active venv.
        if sys.prefix != sys.base_prefix:
            packages = Path(sys.prefix) / "Lib" / "site-packages"
            (env / "Lib/site-packages/inherited.pth").write_text(str(packages) + "\n")
    return subprocess.call([str(python), "-E", "-u", *sys.argv])


def r_candidates():
    candidates = []
    if os.environ.get("R_HOME"):
        candidates.append(Path(os.environ["R_HOME"]) / "bin/Rscript.exe")
    found = shutil.which("Rscript.exe")
    if found:
        candidates.append(Path(found))
    candidates.append(CACHE / ("R-" + R_VERSION) / "bin/Rscript.exe")
    for folder in [CACHE.parent / "Programs", Path(os.environ.get("ProgramFiles", r"C:\Program Files"))]:
        candidates.extend(sorted((folder / "R").glob("R-*/bin/Rscript.exe"), reverse=True))
    return list(dict.fromkeys(p.resolve() for p in candidates if p.is_file()))


def install_r():
    """Use the signed CRAN installer in current-user mode, without file associations."""
    target = CACHE / ("R-" + R_VERSION)
    print(f"Downloading R {R_VERSION} for this user ...")
    filename = f"R-{R_VERSION}-win.exe"
    with TemporaryDirectory(dir=CACHE) as tmp:
        installer = Path(tmp) / filename
        url = f"https://cran.r-project.org/bin/windows/base/old/{R_VERSION}/{filename}"
        with urllib.request.urlopen(url, timeout=180) as src, installer.open("wb") as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)
        if sha256(installer) != R_INSTALLER_SHA256:
            raise RuntimeError("R download checksum failed.")
        print("Installing R for this user ...")
        subprocess.run([str(installer), "/CURRENTUSER", "/VERYSILENT", "/NORESTART", "/NOICONS",
                        "/SUPPRESSMSGBOXES", "/TASKS=", "/COMPONENTS=main,x64", f"/DIR={target}"],
                       timeout=300, check=True)
    return target / "bin/Rscript.exe"


def run_r(exe, action):
    # Supply the script via stdin to support paths containing non-ASCII characters.
    script = (ROOT / "scripts" / "prepare_xcms.R").read_bytes()
    env = dict(os.environ, TMPDIR=".", TMP=".", TEMP=".", SPHINGOLIPID_R_ROOT=str(CACHE / "R"))
    env.pop("R_HOME", None)
    with TemporaryDirectory(dir=CACHE) as scratch:
        process = subprocess.run([str(exe), "--vanilla", "-", action], input=script, cwd=scratch, env=env,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 timeout=120 if action == "probe" else 1200)
    output = process.stdout.decode("utf-8", errors="replace")
    if action != "probe" or process.returncode not in (0, 42):
        (CACHE / "xcms-setup.log").write_text(output, encoding="utf-8")
    fields = dict(line.strip().split("=", 1) for line in output.splitlines()
                  if line.startswith(("R_MINOR=", "XCMS_READY=", "CAMERA_READY=")))
    if process.returncode == 0 and "XCMS_READY" in fields and "CAMERA_READY" not in fields:
        if action == "probe" and fields.get("R_MINOR") in ("4.4", "4.5", "4.6"):
            print("Preparing CAMERA for optional isotope annotation ...")
            try:
                _, version = run_r(exe, "camera")
                if version:
                    return fields["R_MINOR"], version
            except (OSError, subprocess.SubprocessError):
                pass
        print("CAMERA unavailable. Analysis can continue without isotope flags.")
    return fields.get("R_MINOR"), fields.get("XCMS_READY") if process.returncode == 0 else None


def activate_r(exe, minor, version):
    os.environ.pop("SPHINGOLIPID_XCMS_UNAVAILABLE", None)
    os.environ.pop("R_HOME", None)
    os.environ["PATH"] = str(exe.parent) + os.pathsep + os.environ.get("PATH", "")
    library = CACHE / "R" / minor / "library"
    if library.is_dir():
        os.environ["R_LIBS"] = os.pathsep.join(filter(None, [str(library), os.environ.get("R_LIBS")]))
    print(f"XCMS {version} ready ({exe})")


def prepare_xcms():
    compatible = []
    for exe in r_candidates():
        try:
            minor, version = run_r(exe, "probe")
        except (OSError, subprocess.TimeoutExpired):
            continue
        if version:
            return activate_r(exe, minor, version)
        if minor in ("4.4", "4.5", "4.6"):
            compatible.append(exe)
    exe = compatible[0] if compatible else install_r()
    print("Preparing XCMS and its missing dependencies. First-time setup may take several minutes ...")
    minor, version = run_r(exe, "install")
    if not version:
        raise RuntimeError(f"XCMS setup failed. See {CACHE / 'xcms-setup.log'}")
    activate_r(exe, minor, version)


def check_desktop(msms_only):
    import tkinter as tk
    from sphingolipid_toolkit import gui
    from sphingolipid_toolkit.engine import library_path
    from sphingolipid_toolkit.untargeted import UntargetedConfig, run_untargeted

    for sign, count in [("+", 753576), ("-", 348895)]:
        path = library_path(sign)
        with sqlite3.connect(path.as_uri() + "?mode=ro", uri=True) as db:
            if db.execute("SELECT count(*) FROM entries").fetchone()[0] != count:
                raise RuntimeError(f"Invalid library size: {path}")
        print(sign, count, "spectra")
    root = tk.Tk()
    root.withdraw()
    try:
        app = gui.SphinGOlipIDApp(root)
        with TemporaryDirectory(dir=CACHE) as work:
            sample = ROOT / "examples" / "Cer_positive.mzML"
            book = run_untargeted(UntargetedConfig((sample,), Path(work) / "test.xlsx"))
            if not app._load_result_table(book):
                raise RuntimeError("Cannot open test results.")
            rows = app.result_df
            if msms_only:
                if len(rows) != 2 or rows.peak_area.notna().any():
                    raise RuntimeError("MS/MS-only check failed.")
            elif len(rows) != 1 or not rows.peak_area.gt(0).all():
                raise RuntimeError("The XCMS check did not return the expected peak area.")
            print("Desktop check passed:", "MS/MS only" if msms_only else "XCMS peak detection and MS/MS")
    finally:
        root.destroy()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Run a small mzML through the desktop workflow and exit.")
    parser.add_argument("--msms-only", action="store_true", help="Skip R setup and untargeted peak detection.")
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    check_libraries(DATA)
    status = prepare_python()
    if status is not None:
        return status
    sys.path.insert(0, str(ROOT / "src"))
    notice = ""
    if args.msms_only:
        notice = "MS/MS-only mode selected."
    else:
        print("Checking R and XCMS ...")
        try:
            prepare_xcms()
        except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
            if args.check:
                raise
            notice = str(exc)
    if notice:
        print(notice)
        os.environ["SPHINGOLIPID_XCMS_UNAVAILABLE"] = notice
    if args.check:
        check_desktop(args.msms_only)
        return 0
    import tkinter as tk
    from tkinter import messagebox
    from sphingolipid_toolkit.gui import SphinGOlipIDApp, enable_windows_dpi
    enable_windows_dpi()
    root = tk.Tk()
    app = SphinGOlipIDApp(root)
    app.run_status.set("Ready · XCMS available")
    if notice:
        app.run_status.set("MS/MS only · Untargeted peak areas unavailable")
        if not args.msms_only:
            messagebox.showwarning("XCMS unavailable", notice + "\n\nUntargeted MS/MS searches will continue "
                                   "without peak areas. Restart to retry setup. Target lists still work.", parent=root)
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
