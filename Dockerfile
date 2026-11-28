# syntax=docker/dockerfile:1.6

FROM continuumio/miniconda3:latest

LABEL maintainer="Brown Beckley <brownbeckley94@gmail.com>"
LABEL description="Kleboscope - Comprehensive Klebsiella pneumoniae Genomic Typing Platform"

USER root

RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
        jq \
        git \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/kleboscope

COPY environment.yml /opt/kleboscope/environment.yml

RUN --mount=type=cache,target=/opt/conda/pkgs \
    conda env create -f /opt/kleboscope/environment.yml

RUN conda install -y -n kleboscope -c conda-forge -c bioconda fastani

# --- Pin Kaptive to 3.3.2 (latest) --------------------------------------------
# environment.yml previously floated `kaptive>=3.1.0`, which resolved to 3.2.2
# in this image and 3.3.2 on the host — two different database architectures.
# Forcing the version here makes the Dockerfile authoritative regardless of
# what environment.yml currently says, and matches the host env.
RUN conda install -y -n kleboscope -c bioconda kaptive=3.3.2

ENV CONDA_PREFIX=/opt/conda/envs/kleboscope
ENV CONDA_DEFAULT_ENV=kleboscope
ENV PATH=/opt/conda/envs/kleboscope/bin:${PATH}

# --- Numba JIT cache (required by Kaptive 3.x) --------------------------------
# Kaptive 3.x applies @njit(cache=True) at import. Numba writes the JIT cache
# next to its source in site-packages, which is read-only for non-root runtime
# users, causing: RuntimeError: cannot cache function '_cluster_kernel'.
# Setting NUMBA_CACHE_DIR to a world-writable location fixes this for both
# root (build) and non-root (runtime).
ENV NUMBA_CACHE_DIR=/tmp/numba_cache
RUN mkdir -p /tmp/numba_cache && chmod 1777 /tmp/numba_cache

COPY . /opt/kleboscope/

RUN pip install --no-deps --no-build-isolation -e /opt/kleboscope

RUN chmod -R a+rX /opt/kleboscope/kleboscope/modules/ && \
    find /opt/kleboscope/kleboscope/modules/ -type f \
        \( -name "*.py" -o -name "*.pl" -o -name "*.sh" \) \
        -exec chmod a+x {} \;

RUN abricate --setupdb

# --- Kaptive K. pneumoniae reference databases (K and O locus, Kaptive 3.3.x) --
# Kaptive 3.3.x downloads its reference databases lazily on first use unless
# already installed locally. HPC compute nodes have no outbound internet, so
# every Kaptive invocation would fail with "Network error: [Errno -3]"
# and silently record 0 K/O loci.
#
# Fix: `kaptive db install <keyword>` fetches the database from GitHub and
# compiles it to {keyword}.pkl (+ .json metadata sidecar) in $KAPTIVE_DB_DIR,
# which is baked into the image's ENV so every runtime process (root or
# non-root) finds it automatically. At runtime DatabaseManager.get() loads the
# local .pkl and never touches the network. The `assembly` subcommand is kept
# as a backwards-compatible alias in 3.3.x, so klebo_kaptive.py is unchanged.
ENV KAPTIVE_DB_DIR=/opt/kaptive_db
RUN set -e && \
    echo "=== Asserting Kaptive 3.3.2 ===" && \
    python -c "from kaptive import __version__ as v; assert v.startswith('3.3'), f'kaptive {v} resolved - expected 3.3.2'" && \
    echo "  kaptive 3.3.2 ✓" && \
    echo "=== Installing Kaptive KpSC K locus DB ===" && \
    kaptive db install kpsc_k && \
    echo "=== Installing Kaptive KpSC O locus DB ===" && \
    kaptive db install kpsc_o && \
    echo "=== Kaptive DB contents ===" && \
    ls -lh ${KAPTIVE_DB_DIR}/ && \
    test -s ${KAPTIVE_DB_DIR}/kpsc_k.pkl && \
    test -s ${KAPTIVE_DB_DIR}/kpsc_o.pkl && \
    chmod -R a+rX ${KAPTIVE_DB_DIR} && \
    echo "=== Kaptive DBs baked into image at ${KAPTIVE_DB_DIR} ✓ ==="

# --- Warm the numba JIT cache and prove the baked DBs type offline-style ------
# Runs one typing call per locus against a tiny dummy sequence: populates
# /tmp/numba_cache inside the image layer (avoids first-run JIT compile) and
# exercises the exact code path (keyword -> local .pkl -> minimap2) that
# klebo_kaptive.py uses. Dummy failures are tolerated; the .pkl tests above
# are the hard gate.
RUN set -e && \
    printf ">dummy\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n" > /tmp/dummy.fna && \
    ( kaptive assembly kpsc_k /tmp/dummy.fna --out /tmp/dummy_k.tsv >/dev/null 2>&1 || true ) && \
    ( kaptive assembly kpsc_o /tmp/dummy.fna --out /tmp/dummy_o.tsv >/dev/null 2>&1 || true ) && \
    rm -f /tmp/dummy.fna /tmp/dummy_k.tsv /tmp/dummy_o.tsv && \
    echo "=== Kaptive warm-up complete ==="

RUN test -d /opt/kleboscope/kleboscope/modules/mlst_module/db/pubmlst/klebsiella || \
    { echo "[ERROR] MLST scheme missing from build context (kleboscope/modules/mlst_module/db/)"; exit 1; } && \
    ls /opt/kleboscope/kleboscope/modules/mlst_module/db/pubmlst/klebsiella/*.tfa >/dev/null 2>&1 || \
    { echo "[ERROR] No allele files (*.tfa) in packaged MLST scheme"; exit 1; }

RUN if [ ! -f /opt/kleboscope/kleboscope/modules/mlst_module/db/blast/mlst.fa.ndb ]; then \
        bash /opt/kleboscope/kleboscope/modules/mlst_module/scripts/mlst-make_blast_db.sh || \
        { echo "[ERROR] Failed to build db/blast/mlst.fa — check makeblastdb in environment.yml"; exit 1; }; \
    fi && \
    test -f /opt/kleboscope/kleboscope/modules/mlst_module/db/blast/mlst.fa.ndb || \
    { echo "[ERROR] MLST blast index missing (db/blast/mlst.fa)"; exit 1; }

RUN test -f /opt/kleboscope/kleboscope/modules/mge_module/mobileOG-db/beatrix-1-6_v1_all/mobileOG-db-beatrix-1.6.dmnd || \
    { echo "[ERROR] mobileOG-db DIAMOND index missing from build context (kleboscope/modules/mge_module/mobileOG-db/)"; exit 1; }

# --- Build-time verification --------------------------------------------------
# Verifies:
#   * conda-managed bioconda binaries on PATH (abricate, diamond, kaptive)
#   * kaptive imports cleanly without the numba @njit(cache=True) crash
#   * Kaptive K and O loci compiled DBs are present and non-trivial in size
#   * KAPTIVE_DB_DIR points at the baked-in location
RUN set -e && \
    echo "=== Verifying conda-managed bioconda binaries ===" && \
    which abricate diamond kaptive && \
    echo "=== Verifying kaptive imports without numba crash ===" && \
    python -c "import kaptive; print('  kaptive import OK')" && \
    echo "=== Verifying Kaptive offline DBs are baked in ===" && \
    test -s ${KAPTIVE_DB_DIR}/kpsc_k.pkl && \
        echo "  kpsc_k.pkl ✓ ($(stat -c%s ${KAPTIVE_DB_DIR}/kpsc_k.pkl) bytes)" && \
    test -s ${KAPTIVE_DB_DIR}/kpsc_o.pkl && \
        echo "  kpsc_o.pkl ✓ ($(stat -c%s ${KAPTIVE_DB_DIR}/kpsc_o.pkl) bytes)" && \
    echo "=== Verifying KAPTIVE_DB_DIR env var ===" && \
    test "$KAPTIVE_DB_DIR" = "/opt/kaptive_db" && \
        echo "  KAPTIVE_DB_DIR=/opt/kaptive_db ✓" && \
    echo "=== All critical binaries and databases OK ==="

RUN groupadd -g 1000 kleboscope 2>/dev/null || true && \
    useradd -u 1000 -g 1000 -m -s /bin/bash kleboscope 2>/dev/null || true && \
    chown -R 1000:1000 /opt/kleboscope

ENV HOME=/tmp
ENV MAMBA_ROOT_PREFIX=/opt/conda

RUN printf '%s\n' \
    '#!/bin/bash' \
    'set -e' \
    'export CONDA_PREFIX=/opt/conda/envs/kleboscope' \
    'export CONDA_DEFAULT_ENV=kleboscope' \
    'export PATH=${CONDA_PREFIX}/bin:${PATH}' \
    'export LD_LIBRARY_PATH=${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}' \
    'if [ $# -gt 0 ] && [ "${1#-}" != "$1" ]; then' \
    '    set -- kleboscope "$@"' \
    'fi' \
    'exec "$@"' \
    > /usr/local/bin/entrypoint.sh \
    && chmod +x /usr/local/bin/entrypoint.sh

USER 1000:1000

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["kleboscope", "-h"]
