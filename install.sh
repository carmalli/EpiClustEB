#!/usr/bin/env bash
# EpiClustEB installer
# Creates the `epiclusteb` and `EpiClustEB` commands in a directory of your PATH.
# The commands are launchers that use the Python of the EpiClustEB conda environment,
# so the environment does not need to be activated to run the pipeline.

set -euo pipefail

MAIN="EpiClustEB.py"
ENV_NAME="epiclusteb_env"
ENV_GIVEN=0
PREFIX="${HOME}/.local/bin"
CREATE_ENV=0
UNINSTALL=0
NO_PATHS=0
DRY_RUN=0

usage() {
    cat <<EOF
Usage: bash install.sh [options]

Options:
  --prefix DIR     Directory where the commands are created (default: ~/.local/bin)
  --env NAME       Name of the conda environment to use. If not given, the
                   currently active environment is used; if there is none,
                   "epiclusteb_env" and "epiclusteb" are searched for
  --create-env     If the environment does not exist, create it from epiclusteb_env.yml
  --no-paths       Do not modify PipeModules/PipePaths/programs_path
  --dry-run        Install nothing: only show what would change in programs_path
  --uninstall      Remove the installed commands
  -h, --help       Show this help
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix)     PREFIX="$2"; shift 2 ;;
        --env)        ENV_NAME="$2"; ENV_GIVEN=1; shift 2 ;;
        --create-env) CREATE_ENV=1; shift ;;
        --no-paths)   NO_PATHS=1; shift ;;
        --dry-run)    DRY_RUN=1; shift ;;
        --uninstall)  UNINSTALL=1; shift ;;
        -h|--help)    usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
    esac
done

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
WRAPPER="${PREFIX}/epiclusteb"
ALIAS="${PREFIX}/EpiClustEB"

# ---------- Uninstall ----------
if [[ $UNINSTALL -eq 1 ]]; then
    rm -f "$WRAPPER" "$ALIAS"
    echo "Removed: $WRAPPER and $ALIAS"
    exit 0
fi

# ---------- Sanity checks ----------
if [[ ! -f "${REPO_DIR}/${MAIN}" ]]; then
    echo "ERROR: cannot find ${MAIN} in ${REPO_DIR}." >&2
    echo "Run install.sh from the repository folder." >&2
    exit 1
fi
chmod +x "${REPO_DIR}/${MAIN}"

# ---------- Locate update_programs_path.py (scripts/ or repository root) ----------
UPDATER=""
for c in "${REPO_DIR}/scripts/update_programs_path.py" "${REPO_DIR}/update_programs_path.py"; do
    if [[ -f "$c" ]]; then UPDATER="$c"; break; fi
done

# ---------- Find the prefix of a conda environment by name ----------
# Prints the environment path, or returns 1 if it does not exist.
# It does not use `conda run` (it can fail in scripts); it looks in <base>/envs and in `conda env list`.
find_env_prefix() {
    local name="$1" base cand
    command -v conda >/dev/null 2>&1 || return 1
    base="$(conda info --base 2>/dev/null || true)"
    cand="${base}/envs/${name}"
    if [[ -n "$base" && -x "${cand}/bin/python" ]]; then
        echo "$cand"; return 0
    fi
    cand="$(conda env list 2>/dev/null | awk -v n="$name" '$1==n {print $NF}' | head -n 1)"
    if [[ -n "$cand" && -x "${cand}/bin/python" ]]; then
        echo "$cand"; return 0
    fi
    return 1
}

# ---------- Locate (or create) the conda environment ----------
ENV_PREFIX=""
if [[ $ENV_GIVEN -eq 0 && -n "${CONDA_PREFIX:-}" && "${CONDA_DEFAULT_ENV:-base}" != "base" \
      && -x "${CONDA_PREFIX}/bin/python" ]]; then
    # No --env given: use the conda environment that is active right now
    ENV_PREFIX="$CONDA_PREFIX"
    ENV_NAME="${CONDA_DEFAULT_ENV}"
elif command -v conda >/dev/null 2>&1; then
    if [[ $ENV_GIVEN -eq 1 ]]; then
        CANDIDATES=("$ENV_NAME")
    else
        CANDIDATES=("epiclusteb_env" "epiclusteb")
    fi
    for n in "${CANDIDATES[@]}"; do
        if found="$(find_env_prefix "$n")"; then
            ENV_PREFIX="$found"; ENV_NAME="$n"; break
        fi
    done

    if [[ -z "$ENV_PREFIX" && $CREATE_ENV -eq 1 && $DRY_RUN -eq 0 ]]; then
        ENV_FILE="${REPO_DIR}/epiclusteb_env.yml"
        [[ -f "$ENV_FILE" ]] || ENV_FILE="${REPO_DIR}/environment.yml"
        if [[ ! -f "$ENV_FILE" ]]; then
            echo "ERROR: cannot find epiclusteb_env.yml or environment.yml in ${REPO_DIR}." >&2
            exit 1
        fi
        echo "Creating conda environment '${ENV_NAME}' from $(basename "$ENV_FILE")..."
        conda env create -n "$ENV_NAME" -f "$ENV_FILE"
        ENV_PREFIX="$(find_env_prefix "$ENV_NAME")"
    fi
else
    echo "WARNING: conda is not in the PATH."
fi

if [[ -n "$ENV_PREFIX" && -x "${ENV_PREFIX}/bin/python" ]]; then
    PY="${ENV_PREFIX}/bin/python"
    ENV_BIN="${ENV_PREFIX}/bin"
    echo "Conda environment found: ${ENV_PREFIX}"
else
    PY="$(command -v python3 || true)"
    ENV_BIN=""
    if [[ -z "$PY" ]]; then
        echo "ERROR: there is no conda environment and no python3 in the PATH." >&2
        echo "Try: bash install.sh --create-env" >&2
        exit 1
    fi
    if [[ $ENV_GIVEN -eq 1 ]]; then
        echo "WARNING: cannot find the conda environment '${ENV_NAME}'."
    else
        echo "WARNING: cannot find any 'epiclusteb_env' or 'epiclusteb' environment."
    fi
    echo "         ${PY} will be used and the tools (snippy, samtools...) must already be in the PATH."
    echo "         Choose the environment with: bash install.sh --env NAME   (list names with: conda env list)"
    echo "         Or create it with:           bash install.sh --create-env"
fi

# ---------- --dry-run mode: only show the programs_path changes ----------
if [[ $DRY_RUN -eq 1 ]]; then
    if [[ -z "$ENV_BIN" ]]; then
        echo "ERROR: --dry-run needs an existing conda environment (use --env NAME)." >&2
        exit 1
    fi
    if [[ -z "$UPDATER" ]]; then
        echo "ERROR: cannot find update_programs_path.py in ${REPO_DIR}/scripts or in ${REPO_DIR}." >&2
        exit 1
    fi
    "$PY" "$UPDATER" --env-prefix "$ENV_PREFIX" --repo "$REPO_DIR" --dry-run
    echo "(--dry-run: nothing has been installed or modified)"
    exit 0
fi

# ---------- Create the launcher ----------
mkdir -p "$PREFIX"
{
    echo '#!/usr/bin/env bash'
    echo '# Generated by install.sh. Do not edit by hand.'
    if [[ -n "$ENV_BIN" ]]; then
        echo "export PATH=\"${ENV_BIN}:\$PATH\""
    fi
    echo "exec \"${PY}\" \"${REPO_DIR}/${MAIN}\" \"\$@\""
} > "$WRAPPER"
chmod +x "$WRAPPER"
ln -sf "$WRAPPER" "$ALIAS"

echo "Installed: $WRAPPER (alias: $ALIAS)"

# ---------- Update PipeModules/PipePaths/programs_path ----------
if [[ $NO_PATHS -eq 0 ]]; then
    PFILE="${REPO_DIR}/PipeModules/PipePaths/programs_path"
    if [[ ! -f "$PFILE" && -f "${PFILE}.template" ]]; then
        cp "${PFILE}.template" "$PFILE"
        echo "Created programs_path from programs_path.template."
    fi
    if [[ -n "$ENV_BIN" && -n "$UPDATER" ]]; then
        echo "Updating programs_path with the paths of the environment..."
        "$PY" "$UPDATER" --env-prefix "$ENV_PREFIX" --repo "$REPO_DIR" \
            || echo "WARNING: programs_path could not be updated. Run update_programs_path.py by hand."
    else
        echo "WARNING: programs_path was NOT updated (missing conda environment or scripts/update_programs_path.py)."
    fi
fi

# ---------- Add the directory to the PATH if needed ----------
case ":${PATH}:" in
    *":${PREFIX}:"*) ;;
    *)
        LINE="export PATH=\"${PREFIX}:\$PATH\""
        if ! grep -qsF "$LINE" "${HOME}/.bashrc"; then
            echo "" >> "${HOME}/.bashrc"
            echo "# EpiClustEB" >> "${HOME}/.bashrc"
            echo "$LINE" >> "${HOME}/.bashrc"
            echo "Added ${PREFIX} to the PATH in ~/.bashrc."
        fi
        echo "Open a new terminal or run: source ~/.bashrc"
        ;;
esac

# ---------- Quick test ----------
if "$WRAPPER" --help >/dev/null 2>&1; then
    echo "Check OK: 'epiclusteb --help' works."
else
    echo "WARNING: 'epiclusteb --help' failed. Run it by hand to see the error."
fi
