if [ -n "${BASH_VERSION:-}" ] && [ -f "${CONDA_PREFIX:-}/bin/completion/evg.bash" ]; then
    source "${CONDA_PREFIX:-}/bin/completion/evg.bash"
fi
