#!/bin/sh
set -eu
if [ "$#" != 5 ]; then
    echo "Usage: $0 contigs.fna depth.tsv bams_manifest out.tsv threads" >&2
    exit 2
fi
dir=$(dirname "$0")
if [ ! -x "$dir/cairn" ]; then
    "$dir/build.sh"
fi
exec "$dir/cairn" "$@"
