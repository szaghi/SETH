#!/usr/bin/env bash
# The project's pipeline on one toolchain, run by .github/workflows/matrix.yml on each toolchain of the fobos
# [scaffold] matrix, with the fortran-toolchains environment contract: FC, CC, CXX, TOOLCHAIN, TOOLCHAIN_OS and
# TOOLCHAIN_FAMILY (gnu, nvf, intel, lfortran). Created once by fobis scaffold, then the project's: edit it freely. The
# same script runs locally, in `docker run <image>` and in CI.
#
# The families in NONBLOCKING_FAMILIES are evaluated, not enforced, by scripts/ci/evaluate.sh: FoBiS tests-<family>
# only, judged against scripts/ci/<family>-known-failures.txt, always exit 0. LFortran is one, and runs on demand only
# (.github/workflows/lfortran.yml, not in the [scaffold] matrix): its suite takes ~1 h.
set -euo pipefail

NONBLOCKING_FAMILIES="lfortran"
case " $NONBLOCKING_FAMILIES " in *" $TOOLCHAIN_FAMILY "*) exec bash scripts/ci/evaluate.sh ;; esac

echo "toolchain: $TOOLCHAIN ($TOOLCHAIN_OS, $TOOLCHAIN_FAMILY), FC=$FC"
# the separation of time (SELAH), space (GIDEON, SETH) and Riemann (RUTH) operators: no copy in the tests (SELAH issue #2,
# issue #12)
python3 scripts/check_separation.py --self-test
python3 scripts/check_separation.py
fobis fetch
fobis build --mode "tests-$TOOLCHAIN_FAMILY"
bash scripts/run_tests.sh
