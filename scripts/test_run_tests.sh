#!/usr/bin/env bash
# Exercise the source check and runner with isolated fixtures.
set -euo pipefail

scripts_dir=$(cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

check_verdict_source() {
  local name=$1 expected_status=$2 status=0
  cat > "$scratch/source/fixture.f90"
  python3 "$scripts_dir/check_tests.py" "$scratch/source" > "$scratch/source.log" 2>&1 || status=$?
  if [[ "$status" != "$expected_status" ]] ||
     { [[ "$status" == 1 ]] && ! grep -Fq 'verdict needs a matching non-zero failure guard' "$scratch/source.log"; }; then
    printf '%s: expected source check exit %s, got %s\n' "$name" "$expected_status" "$status" >&2
    cat "$scratch/source.log" >&2
    exit 1
  fi
}

mkdir "$scratch/source"
check_verdict_source 'continued branches' 0 <<'FORTRAN'
if (branch) then
   print '(A,L1)', "Are all tests passed? ", &
      & all(ok) ! check each branch
   if (.not. all(ok)) ERROR STOP &
      1
else
   print '(A,L1)', 'Are all tests passed? ', other; if (.not. other) stop 1
endif
FORTRAN
check_verdict_source 'equivalent guard' 0 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', a == 0 .and. b == 0
if (a /= 0 .or. b /= 0) error stop 1
FORTRAN
check_verdict_source 'missing guard' 1 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', all_ok
FORTRAN
check_verdict_source 'comment-only guard' 1 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', all_ok ! if (.not. all_ok) error stop 1
FORTRAN
check_verdict_source 'unrelated stop' 1 <<'FORTRAN'
if (setup_failed) error stop 1
print '(A,L1)', 'Are all tests passed? ', all_ok
FORTRAN
check_verdict_source 'wrong flag' 1 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', all_ok
if (.not. some_ok) error stop 1
FORTRAN
check_verdict_source 'unguarded second verdict' 1 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', all_ok
if (.not. all_ok) error stop 1
print '(A,L1)', 'Are all tests passed? ', other_ok
FORTRAN
check_verdict_source 'partial negation' 1 <<'FORTRAN'
print '(A,L1)', 'Are all tests passed? ', a .and. b
if (.not. a .and. b) error stop 1
FORTRAN

check_runner() (
  local name=$1 output=$2 test_status=$3 label=$4 runner_status=$5 golden=$6
  local actual_status=0
  mkdir -p "$scratch/$name/exe"
  cd "$scratch/$name"
  printf '#!/usr/bin/env bash\nprintf "%%s\\n" %q\nexit %s\n' "$output" "$test_status" > "exe/$name"
  chmod +x "exe/$name"
  if [[ -n "$golden" ]]; then
    printf '%s\n' "$golden" > "$name.result"
  fi

  bash "$scripts_dir/run_tests.sh" > runner.log || actual_status=$?
  if [[ "$actual_status" != "$runner_status" ]] || ! grep -Eq "^  $label +$name([[:space:]]|$)" runner.log; then
    printf '%s: expected %s and runner exit %s, got exit %s\n' "$name" "$label" "$runner_status" "$actual_status" >&2
    cat runner.log >&2
    exit 1
  fi
)

check_runner true_verdict 'Are all tests passed? T' 0 PASS 0 ''
check_runner false_verdict '  Are all tests passed? F  ' 0 FAIL 1 ''
check_runner nonzero_with_true_verdict 'Are all tests passed? T' 2 FAIL 1 ''
check_runner matching_golden '  expected output  ' 0 PASS 0 'expected output'
check_runner mismatched_golden 'wrong output' 0 FAIL 1 'expected output'
check_runner matching_false_golden 'Are all tests passed? F' 0 FAIL 1 'Are all tests passed? F'
check_runner fixture_xfail_nonzero 'Are all tests passed? F' 2 XFAIL 0 ''
check_runner fixture_xfail_zero 'Are all tests passed? F' 0 XPASS 1 ''

# A failure count divisible by 256 used to wrap the runner's exit code to zero.
mkdir -p "$scratch/many/exe"
for ((index = 1; index <= 256; index++)); do
  ln -s "$scratch/nonzero_with_true_verdict/exe/nonzero_with_true_verdict" "$scratch/many/exe/test_$index"
done
status=0
(cd "$scratch/many" && bash "$scripts_dir/run_tests.sh") > "$scratch/many.log" || status=$?
if [[ "$status" != 1 ]] || ! grep -Fxq '0/256 passed' "$scratch/many.log"; then
  cat "$scratch/many.log" >&2
  exit 1
fi

printf '%s\n' 'Source and runner fixtures passed.'

