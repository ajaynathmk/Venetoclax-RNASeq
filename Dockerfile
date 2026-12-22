FROM mambaorg/micromamba:1.5.8

# 1. Build the software environment first so Docker caches this layer
COPY --chown=$MAMBA_USER_ID:$MAMBA_USER_GID envs/environment.lock.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

# 2. Activate the environment for RUN/CMD
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# 3. Fetch the MSigDB gene sets now, so the enrichment step needs no network at run time
RUN Rscript -e 'invisible(msigdbr::msigdbr(species = "Homo sapiens", collection = "H")); cat("msigdbr data cached\n")'

# 4. Copy the pipeline code (data and results stay outside the image)
WORKDIR /pipeline
COPY --chown=$MAMBA_USER_ID:$MAMBA_USER_GID . /pipeline

# Default: full run. Override on the command line, e.g.
#   docker run --rm -v "$PWD":/pipeline venetoclax-rnaseq snakemake --cores 6 --config test_mode=true
CMD ["snakemake", "--cores", "6", "--resources", "net=2", "--printshellcmds"]
