import hashlib
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ORACLE_URL = "https://github.com/voutcn/megahit.git"
ORACLE_COMMIT = "e2342251cadbe1f4a20b671a9794a6ec09931e4e"


def oracle_source_dir():
    configured = Path(os.environ.get(
        "MEGAHIT_ORACLE_SOURCE_DIR", ROOT / "benchmark/tools/megahit-cpp"
    )).expanduser()
    if not configured.is_absolute():
        configured = ROOT / configured
    return configured.resolve()


def oracle_provenance():
    source_dir = oracle_source_dir()
    if not source_dir.is_dir() or not (source_dir / ".git").exists():
        raise ValueError(
            f"missing C++ oracle checkout: {source_dir}; "
            "run `bash benchmark/prepare_oracle.sh --source-only` first"
        )

    def git_bytes(*arguments):
        try:
            return subprocess.check_output(
                ["git", "-C", str(source_dir), *arguments], cwd=ROOT
            )
        except subprocess.CalledProcessError as error:
            raise ValueError(
                f"cannot read C++ oracle checkout {source_dir}: {error}; "
                "run `bash benchmark/prepare_oracle.sh --source-only`"
            ) from error

    expected_url = os.environ.get("MEGAHIT_ORACLE_URL", ORACLE_URL)
    expected_commit = os.environ.get("MEGAHIT_ORACLE_COMMIT", ORACLE_COMMIT)
    actual_url = git_bytes("remote", "get-url", "origin").decode().strip()
    if actual_url != expected_url:
        raise ValueError(
            f"oracle origin URL {actual_url!r} does not match {expected_url!r}"
        )
    actual_commit = git_bytes("rev-parse", "--verify", "HEAD").decode().strip()
    if actual_commit != expected_commit:
        raise ValueError(
            f"oracle revision {actual_commit} does not match pinned {expected_commit}; "
            "run `bash benchmark/prepare_oracle.sh --source-only`"
        )
    untracked = [name for name in git_bytes("ls-files", "--others", "-z").split(b"\0") if name]
    if untracked:
        names = ", ".join(os.fsdecode(name) for name in untracked)
        raise ValueError(f"untracked files in C++ oracle checkout: {names}")

    patch_path = Path(os.environ.get(
        "MEGAHIT_ORACLE_PATCH", ROOT / "benchmark/oracle.patch"
    )).expanduser()
    if not patch_path.is_absolute():
        patch_path = ROOT / patch_path
    patch_bytes = patch_path.read_bytes()
    effective_diff = git_bytes("diff", "--binary", "HEAD")
    if effective_diff != patch_bytes:
        raise ValueError(
            f"effective oracle patch does not match {patch_path}; "
            "run `bash benchmark/prepare_oracle.sh --source-only` to repair it"
        )
    return {
        "commit": actual_commit,
        "url": actual_url,
        "source_dir": str(source_dir),
        "patch_sha256": hashlib.sha256(patch_bytes).hexdigest(),
        "effective_diff_sha256": hashlib.sha256(effective_diff).hexdigest(),
    }


def prepare_oracle_source():
    subprocess.run(
        ["bash", str(ROOT / "benchmark/prepare_oracle.sh"), "--source-only"],
        cwd=ROOT,
        check=True,
    )
    return oracle_provenance()
