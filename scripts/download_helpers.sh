# Shared shell helpers for reference downloads.
# Source from a rule shell after `set -euo pipefail`.
#
# download_retry OUTPUT URL [CURL_ARGS...]
#   Resumable curl download with a bounded retry loop. A failed curl call
#   never counts as success: after the final failed attempt the function
#   removes the partial file and returns nonzero. Successful downloads are
#   renamed into OUTPUT only after curl exits 0 and OUTPUT is non-empty.

download_retry() {
    local output="$1"
    local url="$2"
    shift 2
    local attempts="${BENCH_DOWNLOAD_ATTEMPTS:-100}"
    local delay="${BENCH_DOWNLOAD_RETRY_DELAY:-5}"
    local part="${output}.part"
    local i
    mkdir -p "$(dirname "$output")"
    for i in $(seq 1 "$attempts"); do
        if curl -fL -C - --connect-timeout 30 "$@" -o "$part" "$url"; then
            if [ -s "$part" ]; then
                mv -f "$part" "$output"
                return 0
            fi
            echo "empty download from $url (attempt $i)" >&2
        else
            echo "retry $i: curl failed, resuming $url" >&2
        fi
        sleep "$delay"
    done
    rm -f "$part"
    echo "ERROR: download failed after $attempts attempts: $url" >&2
    return 1
}
