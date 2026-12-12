#!/usr/bin/env bash
# The Python 2.7 environment of 2015 in which frifit ran, and its sources, for tools/oracle/fringe_frifit.py.
#
#   tools/oracle/fringe_frifit_env.sh setup      build it (needs micromamba, a frifit clone, .reference/pypride)
#   tools/oracle/fringe_frifit_env.sh python ... run its Python
#
# What setup does:
#   * an osx-64 (Rosetta on Apple silicon; linux-64 elsewhere) environment "frifit2015" from Anaconda's
#     pkgs/free channel: python 2.7, numpy 1.9.3, scipy 0.16.0, scikit-learn 0.16.1, astropy 1.0.4,
#     matplotlib 1.4.3, numba 0.26, scikit-image 0.11.3, ply. Newer numpy changes what frifit computes:
#     its Kalman filter builds np.matrix([1, np.zeros(1)]), a ragged object array after numpy 1.9.
#   * .reference/frifit: the Python files of frifit at 622de0c (2015-08-14) of its original repository
#     (FRIFIT_GIT_DIR, default ../frifit/.git_orig).
#   * .reference/frifit-shim: vex.py and MultiDict.py of pypride e5b0659, vintlib.py with optimalFit
#     only, classes.py with the two regressions only (the rest of pypride needs its Fortran library).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/mamba}"
ENV=frifit2015
case "${1:-}" in
setup)
  case "$(uname -s)" in Darwin) SUB=osx-64 ;; *) SUB=linux-64 ;; esac
  CONDA_SUBDIR=$SUB micromamba create -y -n $ENV --override-channels -c https://repo.anaconda.com/pkgs/free \
    python=2.7 numpy=1.9 scipy=0.16 scikit-learn=0.16 astropy=1.0 matplotlib=1.4 seaborn numba scikit-image ply
  GIT_DIR="${FRIFIT_GIT_DIR:-$ROOT/../frifit/.git_orig}"
  rm -rf "$ROOT/.reference/frifit" && mkdir -p "$ROOT/.reference/frifit"
  GIT_DIR="$GIT_DIR" git archive 622de0c -- '*.py' | tar -x -C "$ROOT/.reference/frifit"
  P="$ROOT/.reference/pypride/src/pypride"
  S="$ROOT/.reference/frifit-shim"
  rm -rf "$S" && mkdir -p "$S"
  cp "$P/vex.py" "$P/MultiDict.py" "$S/"
  { echo "# shim: optimalFit of pypride e5b0659 vintlib.py:229-243"
    echo "import numpy as np"; echo "from sklearn.grid_search import GridSearchCV"
    echo "from classes import PolynomialRegression, ChebyshevRegression"; echo
    sed -n 229,243p "$P/vintlib.py"; } > "$S/vintlib.py"
  { echo "# shim: PolynomialRegression and ChebyshevRegression of pypride e5b0659 classes.py:54-100"
    echo "import numpy as np"; echo "from numpy.polynomial import chebyshev as cheb"
    echo "from sklearn.base import BaseEstimator"; echo "from sklearn.linear_model import LinearRegression"; echo
    sed -n 54,100p "$P/classes.py"; } > "$S/classes.py"
  ;;
python)
  shift
  cd "$ROOT" && exec micromamba run -n $ENV python "$@"
  ;;
*)
  sed -n 2,6p "$0"; exit 2 ;;
esac
