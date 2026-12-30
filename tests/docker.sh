#!/bin/sh
# Build and test in containers that have GDAL, a compiler, Arrow C++ and
# pyarrow, such as those of https://github.com/hypertidy/gdal-r-ci
# Usage: docker.sh [IMAGE...]
# The source is mounted read-only, the build stays in the container, and there
# is no network. The images are run at the same time.
set -u
cd "$(dirname "$0")/.." || exit 1
I=ghcr.io/hypertidy/gdal-r-python
[ $# -gt 0 ] || set -- $I:gdal-3.12 $I:gdal-3.13 $I:dev
logs=$(mktemp -d)
n=0
for image in "$@"; do
    n=$((n + 1))
    (
        docker run --rm --network none -v "$PWD:/src:ro" --entrypoint sh "$image" -c '
            set -e
            gdal --version
            cmake -S /src -B /tmp/b -DCMAKE_BUILD_TYPE=Release > /tmp/c.log 2>&1 ||
                { cat /tmp/c.log; exit 1; }
            cmake --build /tmp/b --parallel 6
            ctest --test-dir /tmp/b -j4 --output-on-failure
        ' > "$logs/$n" 2>&1 < /dev/null
        echo $? > "$logs/$n.status"
    ) &
done
wait
failed=0
n=0
for image in "$@"; do
    n=$((n + 1))
    status=$(cat "$logs/$n.status")
    if [ "$status" = 0 ]; then
        echo "== $image: OK, $(head -1 "$logs/$n")"
        grep -E "Test +#|warning:" "$logs/$n"
    else
        failed=1
        echo "== $image: FAILED ($status)"
        tail -80 "$logs/$n"
    fi
done
rm -rf "$logs"
exit $failed
