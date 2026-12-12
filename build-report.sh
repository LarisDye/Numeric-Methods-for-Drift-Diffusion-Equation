#!/bin/sh
# 在仓库根目录的 tmp/ 下编译，检查通过后再更新两处阅读副本。
set -eu
cd "$(dirname "$0")"
mkdir -p tmp/latex
(
  cd report
  latexmk -xelatex -halt-on-error -interaction=nonstopmode \
    -file-line-error -outdir=../tmp/latex report.tex
)

log=tmp/latex/report.log
pages=$(sed -nE 's/.*\(([0-9]+) pages?,.*/\1/p' "$log" | tail -n 1)
if [ -z "$pages" ] || [ "$pages" -gt 8 ]; then
  echo "未更新成稿。请检查页数（上限 8 页）及 $log。" >&2
  exit 1
fi
if grep -E '^(Overfull|Missing character:)|undefined (references|citations)|multiply defined' "$log"; then
  echo "未更新成稿。请检查溢出、缺字及交叉引用。" >&2
  exit 1
fi

cmp report/slides.pdf slides.pdf || {
  echo "两份团队展示文件不一致，请核对后同步。" >&2
  exit 1
}
cp tmp/latex/report.pdf report/report.pdf
cp report/report.pdf report.pdf
cmp report/report.pdf report.pdf
echo "已更新 report/report.pdf 和 report.pdf，共 $pages 页。"
