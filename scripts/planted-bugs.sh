#!/bin/sh
# Builds the library once per planted bug (selected with --cfg quillmesh_bug)
# and checks that the test suite fails for every one of them.
set -u
cd "$(dirname "$0")/.." || exit 1
: "${CARGO_TARGET_DIR:=${TMPDIR:-/tmp}/quillmesh-planted}"
export CARGO_TARGET_DIR
log="$CARGO_TARGET_DIR/planted.log"
mkdir -p "$CARGO_TARGET_DIR"

bugs="incircle_cw_sign skip_adaptive closed_diametral flood_crosses_segments duplicate_zero_area"

echo "baseline (no bug)"
if ! RUSTFLAGS="" cargo test --quiet >"$log" 2>&1; then
    cat "$log"
    echo "baseline test suite fails; fix that first"
    exit 1
fi

missed=0
for bug in $bugs; do
    if RUSTFLAGS="--cfg quillmesh_bug=\"$bug\"" cargo test --quiet --no-fail-fast >"$log" 2>&1; then
        echo "MISSED  $bug: every test passed"
        missed=$((missed + 1))
    else
        caught=$(sed -n '/^failures:$/,/^test result/p' "$log" | grep -E '^    [A-Za-z_:0-9]+$' | sort -u | tr -d ' ' | tr '\n' ' ')
        echo "caught  $bug by: $caught"
    fi
done

if [ "$missed" -ne 0 ]; then
    echo "$missed planted bug(s) were not caught"
    exit 1
fi
echo "all planted bugs caught"
