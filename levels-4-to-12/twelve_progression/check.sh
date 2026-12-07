#!/bin/sh
set -eu
cd "$(dirname "$0")"
temp_dir=$(mktemp -d)
trap 'rm -rf "$temp_dir"' EXIT
gzip -dc rank12_slack9.tsv.gz > "$temp_dir/graph.tsv"
c++ -O3 -std=c++20 verify_family_graph.cpp -o "$temp_dir/family"
"$temp_dir/family" "$temp_dir/returns0.tsv" "$temp_dir/returns1.tsv" < "$temp_dir/graph.tsv"
python3 verify_family.py "$temp_dir/returns0.tsv" "$temp_dir/returns1.tsv"
c++ -O3 -std=c++20 verify_short_periods.cpp -o "$temp_dir/short"
"$temp_dir/short" rank12_opt109.tsv < "$temp_dir/graph.tsv"
python3 verify_gap109.py
