#!/bin/sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$ROOT"
PLATFORM=${PLATFORM:-linux/arm64}
IMAGE_TAG=${IMAGE_TAG:-megahit-linux:task2-${PLATFORM#*/}}

command -v docker >/dev/null
command -v python3 >/dev/null
docker info >/dev/null
bash benchmark/prepare_oracle.sh

docker build --platform "$PLATFORM" --tag "$IMAGE_TAG" \
  --file benchmark/Dockerfile.linux .
docker run --rm --platform "$PLATFORM" "$IMAGE_TAG" \
  megahit --test -t 2 -o /tmp/megahit-smoke

PLATFORM="$PLATFORM" IMAGE_TAG="$IMAGE_TAG" python3 - <<'PY'
import hashlib
import json
import os
import subprocess
from pathlib import Path

root = Path.cwd()
platform = os.environ["PLATFORM"]
image = os.environ["IMAGE_TAG"]
command = ["docker", "run", "--rm", "--platform", platform, image, "sha256sum", "/opt/megahit/bin/megahit", "/opt/megahit/bin/megahit_core"]
output = subprocess.check_output(command, text=True)
binaries = {}
for line in output.splitlines():
    digest, path = line.split()
    binaries[Path(path).name] = digest
provenance = {
    "platform": platform,
    "image": image,
    "resolved_image": subprocess.check_output(["docker", "image", "inspect", image, "--format", "{{json .RepoDigests}}"], text=True).strip(),
    "docker_architecture": subprocess.check_output(["docker", "info", "--format", "{{.Architecture}}"], text=True).strip(),
    "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    "smoke_command": ["megahit", "--test", "-t", "2", "-o", "/tmp/megahit-smoke"],
    "binary_sha256": binaries,
    "host_packages_installed": False,
    "image_pushed": False,
}
path = root / "build/linux" / f"prepare-tools-{platform.replace('/', '-')}.json"
path.parent.mkdir(parents=True, exist_ok=True)
path.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
print(f"wrote {path}")
print(f"installed sibling SHA256: {hashlib.sha256(json.dumps(binaries, sort_keys=True).encode()).hexdigest()}")
PY
