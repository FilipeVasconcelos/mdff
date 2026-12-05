#!/bin/bash
# =====================================================================
# Installation des dépendances de compilation de mdff (Ubuntu / Debian)
#
#   ./install_deps.sh --gnu     gfortran + OpenMPI + LAPACK + FFTW3 (défaut)
#   ./install_deps.sh --intel   Intel oneAPI : ifx + Intel MPI + MKL
#   ./install_deps.sh --ifort   Intel oneAPI 2024.2 : ifort (dernière version
#                               qui le fournit) + Intel MPI + MKL
#
# Compilation ensuite (dans src/) :
#   --gnu   : make FCFLAGS="-O2 -ffree-line-length-0 -std=legacy"
#             (avec -DGFORTRAN ajouté à CPPDEFS dans le makefile)
#   --intel : source /opt/intel/oneapi/setvars.sh ; make FC=mpiifx
#   --ifort : source /opt/intel/oneapi/setvars.sh ; make FC=mpiifort
#
# Note : avec Intel MPI, "mpif90" appelle gfortran par défaut.
#        Utiliser mpiifx (ifx) ou mpiifort (ifort).
# =====================================================================
set -euo pipefail

INTEL_REPO=https://apt.repos.intel.com
IFORT_VERSION=2024.2

usage() {
  sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'
  exit "${1:-0}"
}

SUDO=""
if [ "$(id -u)" -ne 0 ]; then SUDO=sudo; fi

COMMON_PKGS="make cpp bc liblapack-dev libfftw3-dev"

install_gnu() {
  $SUDO apt-get update
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get install -y \
    $COMMON_PKGS gfortran libopenmpi-dev openmpi-bin
  echo
  echo "OK : $(gfortran --version | head -n 1)"
  echo "     $(command -v mpif90)"
}

add_intel_repo() {
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get update
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get install -y wget gpg ca-certificates
  if ! wget -q -O- "$INTEL_REPO/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB" \
       | gpg --dearmor | $SUDO tee /usr/share/keyrings/oneapi-archive-keyring.gpg > /dev/null ; then
    echo "ERREUR : impossible de joindre $INTEL_REPO" >&2
    echo "         (réseau ou proxy : autoriser apt.repos.intel.com)" >&2
    exit 1
  fi
  echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] $INTEL_REPO/oneapi all main" \
    | $SUDO tee /etc/apt/sources.list.d/oneAPI.list > /dev/null
  $SUDO apt-get update
}

install_intel() {
  local fortran_pkg=$1 wrapper=$2 compiler=$3
  add_intel_repo
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get install -y \
    $COMMON_PKGS "$fortran_pkg" intel-oneapi-mpi-devel intel-oneapi-mkl-devel
  # vérification dans un sous-shell (setvars.sh n'aime pas "set -u")
  bash -c "set +u; source /opt/intel/oneapi/setvars.sh > /dev/null; \
           $compiler --version | head -n 1; command -v $wrapper"
  echo
  echo "OK. Dans chaque nouveau terminal (ou dans ~/.bashrc) :"
  echo "  source /opt/intel/oneapi/setvars.sh"
  echo "puis dans src/ :  make FC=$wrapper"
}

case "${1:---gnu}" in
  --gnu)   install_gnu ;;
  --intel) install_intel intel-oneapi-compiler-fortran mpiifx ifx ;;
  --ifort) install_intel "intel-oneapi-compiler-fortran-$IFORT_VERSION" mpiifort ifort ;;
  -h|--help) usage 0 ;;
  *) usage 1 ;;
esac
