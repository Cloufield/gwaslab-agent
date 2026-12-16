#!/usr/bin/env bash
# Build docs/assets/gwaslab-agent-demo.gif (and an MP4 copy) for the README.
#
# Needs: ffmpeg and gifski (brew install ffmpeg gifski), and a Python with Pillow.
# The scenes reuse figures already in docs/images; nothing is run.
#
#   GWASLAB_PY=/path/to/env/bin/python docs/assets/demo/build.sh
set -euo pipefail

DEMO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$DEMO_DIR/../../.." && pwd)"
PY="${GWASLAB_PY:-python}"
WORK="${DEMO_WORK:-$(mktemp -d)}"
FPS="${DEMO_FPS:-15}"
OUT_GIF="$ROOT/docs/assets/gwaslab-agent-demo.gif"
OUT_MP4="$ROOT/docs/assets/gwaslab-agent-demo.mp4"

echo "work folder: $WORK"
rm -rf "$WORK/frames"
mkdir -p "$WORK"

# 1. Draw every scene into one numbered frame sequence.
"$PY" "$DEMO_DIR/compose.py" --root "$ROOT" --work "$WORK" --fps "$FPS"

# 2. Encode. Quality below ~95 leaves faint traces of earlier scenes after cross-fades.
gifski --quiet --fps "$FPS" --quality "${DEMO_QUALITY:-95}" -o "$OUT_GIF" "$WORK"/frames/*.png
ffmpeg -loglevel error -y -framerate "$FPS" -i "$WORK/frames/%05d.png" \
  -c:v libx264 -pix_fmt yuv420p -crf 22 -movflags +faststart "$OUT_MP4"

ls -lh "$OUT_GIF" "$OUT_MP4"
