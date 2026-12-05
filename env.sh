# Source this file in Bash before running OpenFOAM/HyStrath commands manually:
#   source env.sh

_hfoam_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export HFOAM="$_hfoam_dir"
export WM_PROJECT_DIR="$HFOAM/.openfoam"
export LD_LIBRARY_PATH="$WM_PROJECT_DIR/lib"
export FOAM_MPI=dummy
export FOAM_SIGFPE=1

case ":$PATH:" in
    *":$WM_PROJECT_DIR/bin:"*) ;;
    *) export PATH="$WM_PROJECT_DIR/bin:$PATH" ;;
esac

unset _hfoam_dir
