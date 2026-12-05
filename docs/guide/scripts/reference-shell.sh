#!/usr/bin/env bash
# Build the port used in the comparison and open a shell with both CLIs.
# Run in the repository root after preparing inputs/ and refs/.
set -euo pipefail
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
git archive 897ff585fc57a4cf64c5f40e5f4ecf2061953524 | tar -x -C "$work"
(
  cd "$work"
  uv build --wheel --python 3.12
  uv export --locked --no-dev --no-emit-project -o deps.txt
)
docker buildx build --load --platform linux/amd64 -t mango-docs-reference reference/
docker run -it --rm --platform linux/amd64 --user "$(id -u):$(id -g)" \
  -v "$PWD:/analysis" -w /analysis -v "$work:/port-build:ro" \
  -e MANGO_DRIVER=/opt/mango/src/mango_SRA.R -e UV_CACHE_DIR=/tmp/uv-cache \
  -e MPLCONFIGDIR=/tmp/mpl -e XDG_CACHE_HOME=/tmp/cache mango-docs-reference bash -ec '
    python -m pip install --no-cache-dir --target /tmp/tools uv==0.13.12
    /tmp/tools/bin/uv venv --python /usr/bin/python3.12 /tmp/port
    /tmp/tools/bin/uv pip install --python /tmp/port/bin/python -r /port-build/deps.txt /port-build/dist/*.whl
    export PATH="/tmp/port/bin:$PATH"
    exec bash --norc
  '
