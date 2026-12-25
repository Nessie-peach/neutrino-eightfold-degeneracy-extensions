#!/bin/bash
# 下载综述引用的 arXiv PDF 并核对 SHA-256。
# 用法：bash fetch_sources.sh [--force]
set -euo pipefail
cd "$(dirname "$0")"

FORCE=0
if [[ "${1:-}" == "--force" ]]; then
  FORCE=1
fi

fetch_once() {
  local arxiv="$1" out="$2"
  local tmp="${out}.part"
  local attempt
  for attempt in 1 2 3 4 5; do
    rm -f "$tmp"
    if curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 --max-time 180 -o "$tmp" "https://arxiv.org/pdf/$arxiv"; then
      mv "$tmp" "$out"
      return 0
    fi
    echo "download attempt $attempt failed for $arxiv; retrying" >&2
    rm -f "$tmp"
    sleep 2
  done
  echo "failed to download $arxiv after 5 attempts" >&2
  return 1
}

sha_of() {
  shasum -a 256 "$1" | awk '{print $1}'
}

fetch_one() {
  local arxiv="$1" out="$2" sha="$3"
  if [[ "$FORCE" == "1" || ! -f "$out" ]]; then
    echo "downloading $arxiv -> $out"
    fetch_once "$arxiv" "$out"
  fi
  local actual
  actual="$(sha_of "$out")"
  if [[ "$actual" != "$sha" ]]; then
    echo "SHA-256 mismatch for $out: expected $sha, got $actual; redownloading once" >&2
    rm -f "$out"
    fetch_once "$arxiv" "$out"
    actual="$(sha_of "$out")"
    if [[ "$actual" != "$sha" ]]; then
      echo "SHA-256 mismatch persists for $out: expected $sha, got $actual" >&2
      echo "arXiv may have posted a new version; check sources/manifest.json before updating citations." >&2
      exit 1
    fi
  fi
  echo "ok $out"
}

fetch_one "hep-ph/0112119" "Barger_2002.pdf" "a91d0565af144b48036e500f30e23adb9db5c20de12b7c6372d41827faf487a4"
fetch_one "2410.05380" "2410.05380.pdf" "66ff020fea48d04fe703e99559d625ed3d0bacfc36cbf619b8df16652d54194f"
fetch_one "2612.27390" "2612.27390.pdf" "7a502ed70cbf378070e5d2d121cab474af5bf0e05c5edeec6f89db71f8c90bbb"
fetch_one "2612.18488" "2612.18488.pdf" "7fd16757ab9947abf1ead61a22e3c51e5f155a86eb69b51a0bba043fa5064947"
fetch_one "2609.37895" "2609.37895.pdf" "92c9621f9c78c55df8bcb22a0633ee3f1e230b8f5357678d5f7df4e1ea859745"
fetch_one "2610.12208" "2610.12208.pdf" "65cc20a1079428340c925ea56d771a95a16b824db1cc579da8ef7acc7df0d94e"
fetch_one "2510.19888" "2510.19888.pdf" "caec93480fea8d550e0ea5c5a3a96ca4bf3f50ac4441ed93e898158c14957dbe"
fetch_one "2612.18576" "2612.18576.pdf" "6201ac3d40789df43d8579d29b4316a9bf443cef403790bece0a801bf917b301"
fetch_one "2503.23291" "DUNE_Science_2025.pdf" "6c003c2f4bd1de00546aa9476e07b00c28dda3f36b486bbf96e4b80fe52d5c11"

echo "all sources present and verified"
