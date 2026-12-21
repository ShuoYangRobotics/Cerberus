#!/bin/bash
# Download the authors' indoor bag with motion-capture ground truth (556 MB) and, with
# "campus" as second argument, the Go1 campus bag (1.3 GB), from the Google Drive folder in
# the README (https://drive.google.com/drive/folders/13GsFDaBkDrslOl9BfE4AJnOn3ECDXVnc).
# Usage: docker/fetch_data.sh <data dir> [campus]
set -euo pipefail
dest=${1:?usage: fetch_data.sh <data dir> [campus]}
mkdir -p "$dest"
fetch() {  # <drive file id> <file name>
    local id=$1 name=$2 page uuid
    [ -s "$dest/$name" ] && { echo "$name present"; return; }
    page=$(curl -sL "https://drive.google.com/uc?export=download&id=$id")
    uuid=$(printf '%s' "$page" | grep -o 'name="uuid" value="[^"]*"' | cut -d'"' -f4 || true)
    curl -fL -C - -o "$dest/$name" \
        "https://drive.usercontent.google.com/download?id=$id&export=download&confirm=t&uuid=$uuid"
}
fetch 1aZ_UZR4w2SmutNq0JYNhzmKhUScfsafP indoor_with_ground_truth_1.bag
if [ "${2:-}" = campus ]; then fetch 1UinyXOQiVSPG6n2weYvekvP9NVV8_CLe campus.bag; fi
