#!/bin/bash
# 一键复核：下载并核对 9 个来源 PDF，检查 104 项数字—页码断言与 237 条正文引用的页码范围。
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p ../results

echo "== fetch_sources =="
bash fetch_sources.sh

echo "== verify_claims =="
python3 verify_claims.py | tee ../results/verification_report.txt

echo "== check_citations =="
python3 check_citations.py | tee ../results/citation_audit.txt
