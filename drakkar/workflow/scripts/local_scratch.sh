# Source from a rule's shell block to work on node-local disk instead of NFS.
#
# Pressed HMM libraries (hmmscan) and MMseqs2 databases/temp folders are read
# and written in many small random operations. On the shared filesystem that
# loads the metadata servers, so stage them locally, work there and clean up.
#
# Scratch root, first usable of: $DRAKKAR_SCRATCH, $SLURM_TMPDIR, /tmp, /dev/shm.
# $TMPDIR is deliberately not used: it may point at shared storage.

drakkar_scratch_root() {
    local d
    for d in "${DRAKKAR_SCRATCH:-}" "${SLURM_TMPDIR:-}" /tmp /dev/shm; do
        if [ -n "$d" ] && [ -d "$d" ] && [ -w "$d" ]; then
            echo "$d"
            return 0
        fi
    done
    echo "drakkar: no writable local scratch directory" >&2
    return 1
}

# Create a private scratch directory, removed when the shell exits.
drakkar_scratch_init() {
    local root
    root=$(drakkar_scratch_root) || return 1
    DRAKKAR_SCRATCH_DIR=$(mktemp -d "$root/${USER:-drakkar}.drakkar.XXXXXX") || return 1
    trap 'rm -rf "$DRAKKAR_SCRATCH_DIR"' EXIT
}

# Copy a pressed HMM library (<prefix>.h3f/.h3i/.h3m/.h3p) into the scratch
# directory and print the local prefix.
drakkar_stage_hmm() {
    local db=$1
    cp "$db".h3? "$DRAKKAR_SCRATCH_DIR"/ || return 1
    echo "$DRAKKAR_SCRATCH_DIR/$(basename "$db")"
}

# Copy an MMseqs2 database (<prefix> and <prefix>.*, including any index) into
# the scratch directory and print the local prefix.
drakkar_stage_mmseqs_db() {
    local db=$1
    cp "$db" "$db".* "$DRAKKAR_SCRATCH_DIR"/ || return 1
    echo "$DRAKKAR_SCRATCH_DIR/$(basename "$db")"
}
