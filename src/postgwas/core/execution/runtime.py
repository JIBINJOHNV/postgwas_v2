import os
import math
import multiprocessing
from datetime import datetime
from pathlib import Path
import argparse
import glob
import re
import sys
import subprocess
import shutil


## auto_detect_workers
## create_default_log(prefix="log", sample_id=None, outdir=None)
## validate_path( must_exist=True, must_be_file=False, must_be_dir=False, create_if_missing=False, must_not_be_empty=False,
    ## allowed_suffixes=None, dir_must_have_files=False, dir_require_nonempty_files=None, dir_nonempty_suffixes=None,
    # dir_forbid_empty_files=False)

## detect_total_memory_gb()

## validate_plink_prefix
## safe_thread_count(requested_threads, gb_per_thread = 20)
## run_cmd(cmd)




_ASCII_IDENTIFIER = re.compile(r"[A-Za-z0-9_-]+")


def validate_dataset_identifier(value: str, *, label="dataset_id", error_type=ValueError) -> str:
    """Validate one literal dataset identifier shared by CLI and sample sheets."""
    if not isinstance(value, str) or _ASCII_IDENTIFIER.fullmatch(value) is None:
        raise error_type(f"{label} must use only ASCII letters, digits, underscores (_) and hyphens (-).")
    return value


def validate_alphanumeric(value: str) -> str:
    if value is None:
        raise argparse.ArgumentTypeError("Value cannot be empty.")
    v = value.strip()
    if _ASCII_IDENTIFIER.fullmatch(v) is None:
        raise argparse.ArgumentTypeError(
            f"Invalid value '{value}': must contain only letters, digits, and underscores."
        )
    return v



def require_executable(name: str):
    """
    Ensure an external executable exists in PATH.
    """
    if shutil.which(name) is None:
        raise EnvironmentError(
            f"❌ Required executable not found in PATH: '{name}'\n"
            f"👉 Please install it or activate the correct environment."
        )


# ------------------------------------------------------------
# Reusable command runner with clean failure messages
# ------------------------------------------------------------
def run_cmd(cmd, check=True, shell=None, capture_output=True, text=True):
    """
    Simple, generalised subprocess runner.
    - If shell is not provided:
        * list command  -> shell=False
        * string command -> shell=True
    """
    # Auto-detect shell if not specified
    if shell is None:
        shell = isinstance(cmd, str)

    try:
        result = subprocess.run(
            cmd,
            check=check,
            shell=shell,
            capture_output=capture_output,
            text=text
        )
        return result

    except FileNotFoundError:
        raise FileNotFoundError(
            f"❌ Executable not found: {cmd}\n"
            "Ensure it is installed and available in your PATH."
        )

    except subprocess.CalledProcessError as e:
        raise RuntimeError(
            f"❌ Command failed with exit code {e.returncode}:\n"
            f"   {cmd}\n"
            "--------------- stderr ---------------\n"
            f"{e.stderr}"
        ) from e



def infer_mount_root(*paths):
    """
    Infer the deepest common parent directory across all input paths.
    """
    resolved = [str(Path(p).expanduser().resolve()) for p in paths]
    common = os.path.commonpath(resolved)
    return Path(common)


def auto_detect_workers():
    """
    Universal CPU auto-detection.
    - Works on macOS, Linux, Windows
    - Respects SLURM limits
    - Respects Docker / cgroup v1 & v2 CPU quotas
    - Leaves 1–2 CPUs free for system stability
    """

    # ----------------------------------------------------
    # 1) SLURM limits (authoritative on HPC)
    # ----------------------------------------------------
    slurm_vars = [
        "SLURM_CPUS_PER_TASK",
        "SLURM_CPUS_ON_NODE",
        "SLURM_JOB_CPUS_PER_NODE",
    ]

    for var in slurm_vars:
        val = os.environ.get(var)
        if val:
            # Handle formats like "16", "16(x2)"
            try:
                cpus = int(val.split("(")[0])
                return max(1, cpus - 1)
            except ValueError:
                pass

    # ----------------------------------------------------
    # 2) cgroup v2 (modern Docker / Kubernetes)
    # ----------------------------------------------------
    try:
        cpu_max_path = "/sys/fs/cgroup/cpu.max"
        if os.path.exists(cpu_max_path):
            quota, period = open(cpu_max_path).read().strip().split()
            if quota != "max":
                cpus = int(quota) // int(period)
                if cpus > 0:
                    return max(1, cpus - 2)
    except Exception:
        pass

    # ----------------------------------------------------
    # 3) cgroup v1 (older Docker)
    # ----------------------------------------------------
    try:
        quota_path = "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
        period_path = "/sys/fs/cgroup/cpu/cpu.cfs_period_us"

        if os.path.exists(quota_path) and os.path.exists(period_path):
            quota = int(open(quota_path).read())
            period = int(open(period_path).read())

            if quota > 0 and period > 0:
                cpus = quota // period
                if cpus > 0:
                    return max(1, cpus - 2)
    except Exception:
        pass

    # ----------------------------------------------------
    # 4) OS fallback (macOS / Linux / Windows)
    # ----------------------------------------------------
    try:
        cpus = multiprocessing.cpu_count()
        return max(1, cpus - 1)
    except Exception:
        return 1


def auto_detect_ram_gb():
    """
    Universal RAM auto-detection.
    - Respects SLURM memory limits
    - Respects Docker / cgroup v1 & v2 memory limits
    - Works on Linux, macOS, Windows
    - Returns total usable RAM in GB (float)
    """

    # ----------------------------------------------------
    # 1) SLURM memory limits (authoritative on HPC)
    # ----------------------------------------------------
    slurm_mem = os.environ.get("SLURM_MEM_PER_NODE")
    if slurm_mem and slurm_mem.isdigit():
        # SLURM reports MB
        return float(slurm_mem) / 1024

    slurm_mem_cpu = os.environ.get("SLURM_MEM_PER_CPU")
    if slurm_mem_cpu and slurm_mem_cpu.isdigit():
        slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
        if slurm_cpus and slurm_cpus.isdigit():
            return (float(slurm_mem_cpu) * int(slurm_cpus)) / 1024

    # ----------------------------------------------------
    # 2) cgroup v2 memory limit (modern Docker / Kubernetes)
    # ----------------------------------------------------
    try:
        mem_max_path = "/sys/fs/cgroup/memory.max"
        if os.path.exists(mem_max_path):
            val = open(mem_max_path).read().strip()
            if val != "max":
                return int(val) / 1024**3
    except Exception:
        pass

    # ----------------------------------------------------
    # 3) cgroup v1 memory limit (older Docker)
    # ----------------------------------------------------
    try:
        mem_limit_path = "/sys/fs/cgroup/memory/memory.limit_in_bytes"
        if os.path.exists(mem_limit_path):
            val = int(open(mem_limit_path).read())
            # Docker sometimes reports a huge number when unlimited
            if val < 1 << 60:
                return val / 1024**3
    except Exception:
        pass

    # ----------------------------------------------------
    # 4) Linux host RAM (/proc/meminfo)
    # ----------------------------------------------------
    try:
        if os.path.exists("/proc/meminfo"):
            with open("/proc/meminfo") as f:
                for line in f:
                    if line.startswith("MemTotal"):
                        kb = int(line.split()[1])
                        return kb / 1024 / 1024
    except Exception:
        pass

    # ----------------------------------------------------
    # 5) macOS
    # ----------------------------------------------------
    try:
        ram_bytes = int(
            subprocess.check_output(["sysctl", "-n", "hw.memsize"]).strip()
        )
        return ram_bytes / 1024**3
    except Exception:
        pass

    # ----------------------------------------------------
    # 6) Absolute fallback
    # ----------------------------------------------------
    return 0.0



def safe_thread_count(
    requested_threads,
    gb_per_thread=20,
    *,
    available_ram_gb=None,
    reporter=print,
    enforce_memory_budget=False,
):
    """Bound a parallel task count by an explicit or detected RAM budget.

    The historical name is retained because existing callers use this helper
    for thread counts. ``available_ram_gb`` lets orchestration code apply its
    already resolved ``--memory-gb`` budget instead of silently consulting host
    RAM again. When it is omitted, :func:`auto_detect_ram_gb` supplies a
    scheduler- and cgroup-aware fallback. Pass ``reporter=None`` when the caller
    records the decision through its canonical logger.
    ``enforce_memory_budget=True`` requires a finite explicit budget large
    enough for one task; it never silently launches an over-budget worker.
    """
    requested = max(1, int(requested_threads))
    memory_per_task = float(gb_per_thread)
    if not math.isfinite(memory_per_task) or memory_per_task <= 0:
        raise ValueError("gb_per_thread must be a finite value greater than zero")

    if enforce_memory_budget and available_ram_gb is None:
        raise ValueError(
            "An explicit --memory-gb / execution.memory_gb budget is required "
            "when enforcing worker memory."
        )
    total_ram_gb = (
        float(auto_detect_ram_gb())
        if available_ram_gb is None
        else float(available_ram_gb)
    )
    if not math.isfinite(total_ram_gb) or total_ram_gb <= 0:
        if enforce_memory_budget:
            raise ValueError(
                "--memory-gb / execution.memory_gb must be finite and greater "
                "than zero."
            )
        if reporter is not None:
            reporter(
                "Available RAM could not be determined; keeping %d parallel task(s)."
                % requested
            )
        return requested

    if enforce_memory_budget and total_ram_gb < memory_per_task:
        raise ValueError(
            "The --memory-gb / execution.memory_gb budget (%.3f GB) cannot "
            "fit one worker requiring %.3f GB. Increase the memory budget "
            "before starting analysis."
            % (total_ram_gb, memory_per_task)
        )
    memory_limit = max(1, int(total_ram_gb // memory_per_task))
    selected = min(requested, memory_limit)
    if reporter is not None:
        if selected < requested:
            reporter(
                "Reducing parallel tasks from %d to %d for %.1f GB available "
                "and %.1f GB per task."
                % (requested, selected, total_ram_gb, memory_per_task)
            )
        else:
            reporter(
                "Using %d parallel task(s) within %.1f GB available at %.1f GB "
                "per task."
                % (selected, total_ram_gb, memory_per_task)
            )
    return selected




def create_default_log(prefix="log", sample_id=None, outdir=None):
    """
    Create a unified default log filename for any module.

    Parameters
    ----------
    prefix : str
        Module name prefix (e.g., 'flames', 'susie', 'magma').
    sample_id : str or None
        Optional sample or phenotype name (e.g., 'PGC3_SCZ').
    outdir : str or Path or None
        Output directory where log should be placed. Default: current working directory.

    Returns
    -------
    str : Full path to log file.
    """
    if outdir is None:
        outdir = Path.cwd()
    else:
        outdir = Path(outdir).expanduser().resolve()

    outdir.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    if sample_id:
        filename = f"{prefix}_{sample_id}_{timestamp}.log"
    else:
        filename = f"{prefix}_{timestamp}.log"

    return str(outdir / filename)


def validate_path(
    must_exist=False,
    must_be_file=False,
    must_be_dir=False,
    create_if_missing=False,
    must_not_be_empty=False,
    allowed_suffixes=None,

    # ---- NEW DIRECTORY RULES ----
    dir_must_have_files=False,
    dir_require_nonempty_files=None,
    dir_nonempty_suffixes=None,
    dir_forbid_empty_files=False,
):
    """
    Generalized path validator with expanded directory/file checks.
    """

    def _validator(path_str):
        p = Path(path_str)

        # ------------------------------------------------------------
        # CREATE DIRECTORY IF MISSING
        # ------------------------------------------------------------
        if create_if_missing:
            if p.exists() and not p.is_dir():
                raise argparse.ArgumentTypeError(f"❌ Expected a directory but got file: {p}")
            if not p.exists():
                try:
                    p.mkdir(parents=True, exist_ok=True)
                except Exception as e:
                    raise argparse.ArgumentTypeError(f"❌ Cannot create directory {p}: {e}")
            return p

        # ------------------------------------------------------------
        # BASIC EXISTENCE + TYPE CHECKS
        # ------------------------------------------------------------
        if must_exist and not p.exists():
            raise argparse.ArgumentTypeError(f"❌ Path does not exist: {p}")

        if must_be_file and not p.is_file():
            raise argparse.ArgumentTypeError(f"❌ Expected a file but got: {p}")

        if must_be_dir and not p.is_dir():
            raise argparse.ArgumentTypeError(f"❌ Expected a directory but got: {p}")

        # ------------------------------------------------------------
        # FILE-SPECIFIC CHECKS
        # ------------------------------------------------------------
        if p.is_file():
            if must_not_be_empty and p.stat().st_size == 0:
                raise argparse.ArgumentTypeError(f"❌ File is empty: {p}")

            if allowed_suffixes:
                suffix = "".join(p.suffixes)
                allowed = {s if s.startswith(".") else f".{s}" for s in allowed_suffixes}
                if suffix not in allowed:
                    raise argparse.ArgumentTypeError(
                        f"❌ Invalid suffix '{suffix}' for {p}. Allowed: {sorted(allowed)}"
                    )
            return p

        # ------------------------------------------------------------
        # DIRECTORY-SPECIFIC CHECKS
        # ------------------------------------------------------------
        if p.is_dir():
            files = [f for f in p.iterdir() if f.is_file()]

            # ---- Require directory not to be empty ----
            if dir_must_have_files and len(files) == 0:
                raise argparse.ArgumentTypeError(f"❌ Directory contains no files: {p}")

            # ---- STRICT MODE: no empty files allowed ----
            if dir_forbid_empty_files:
                empty_files = [f for f in files if f.stat().st_size == 0]
                if empty_files:
                    raise argparse.ArgumentTypeError(
                        "❌ Directory contains empty files:\n" +
                        "\n".join(f"   - {f}" for f in empty_files)
                    )

            # ---- NEW RULE: At least N non-empty files ----
            if dir_require_nonempty_files is not None:
                # Decide which files count
                if dir_nonempty_suffixes:
                    allowed = {s if s.startswith(".") else f".{s}"
                               for s in dir_nonempty_suffixes}
                    relevant = [
                        f for f in files
                        if "".join(f.suffixes) in allowed
                    ]
                else:
                    relevant = files

                nonempty = [f for f in relevant if f.stat().st_size > 0]

                if len(nonempty) < dir_require_nonempty_files:
                    raise argparse.ArgumentTypeError(
                        f"❌ Directory requires at least "
                        f"{dir_require_nonempty_files} non-empty files "
                        f"(found {len(nonempty)}).\nDirectory: {p}"
                    )

            return p

        return p

    return _validator


# ------------------------------
# Reuse argparse validator manually
# ------------------------------
def apply_validator(validator, path_str):
    """
    Apply an argparse-style validator manually.
    Useful when validating paths from config/YAML (not from CLI).
    """
    try:
        return validator(path_str)
    except argparse.ArgumentTypeError as e:
        raise ValueError(str(e))




def validate_plink_prefix(prefix: str):
    prefix = Path(prefix)

    bed = prefix.with_suffix(".bed")
    bim = prefix.with_suffix(".bim")
    fam = prefix.with_suffix(".fam")

    missing = [p for p in (bed, bim, fam) if not p.exists()]
    if missing:
        missing_list = "\n".join([f"  - {str(m)}" for m in missing])
        raise FileNotFoundError(
            f"PLINK reference panel prefix is incomplete.\n"
            f"Missing files:\n{missing_list}"
        )
    return prefix






def validate_prefix_files(prefix: str, suffixes):
    """
    General-purpose validator:
    Accepts prefix + list of suffixes or wildcard patterns.
    Example suffixes:
        [".bed", ".bim", ".fam"]
        ["*.vcf.gz"]
        ["*_scores.txt.gz"]
    """
    prefix = Path(prefix)

    if isinstance(suffixes, str):
        suffixes = [suffixes]

    missing = []

    for suf in suffixes:

        # 1️⃣ Wildcard patterns: "*.vcf.gz", "*txt"
        if "*" in suf:
            pattern = str(prefix) + suf
            files = [Path(f) for f in glob.glob(pattern)]

        # 2️⃣ Direct suffixes: ".bed", ".bim", ".fam"
        else:
            # DO NOT use .with_suffix() → breaks prefixes with dots
            f = Path(str(prefix) + suf)
            files = [f] if f.exists() else []

        # Validate existence + non-empty
        valid = [f for f in files if f.exists() and f.stat().st_size > 0]

        if not valid:
            missing.append(str(prefix) + suf)

    if missing:
        raise FileNotFoundError("Missing required files:\n" + "\n".join(missing))

    return str(prefix)


def detect_total_memory_gb():
    """
    Safely detect total physical memory (RAM) in GB.
    Works on macOS, Linux, and Windows — never fails.
    """

    # Try psutil (best, cross-platform)
    try:
        import psutil
        return psutil.virtual_memory().total // (1024**3)
    except Exception:
        pass

    # Linux fallback: /proc/meminfo
    if os.path.exists("/proc/meminfo"):
        try:
            with open("/proc/meminfo") as f:
                for line in f:
                    if line.startswith("MemTotal:"):
                        kb = int(line.split()[1])
                        return (kb * 1024) // (1024**3)
        except Exception:
            pass

    # macOS fallback: sysctl
    if sys.platform == "darwin":
        try:
            out = subprocess.check_output(["sysctl", "-n", "hw.memsize"])
            return int(out.strip()) // (1024**3)
        except Exception:
            pass

    # Windows fallback (psutil usually works here)
    if sys.platform == "win32":
        try:
            import psutil
            return psutil.virtual_memory().total // (1024**3)
        except Exception:
            pass

    # Last safe fallback
    return 4  # assume at least 4GB
