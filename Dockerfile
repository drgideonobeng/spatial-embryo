# Use a lightweight miniconda base
FROM mambaorg/micromamba:1.5.3

# Install system libraries required by R spatial packages and hdf5
USER root
RUN apt-get update && apt-get install -y \
    git \
    procps \
    libhdf5-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
    fonts-liberation build-essential && \
    apt-get clean && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

# Create a single unified environment with both the R and Python spatial stacks.
# NOTE: bioconductor-rhdf5 is installed here (as a pre-built, ABI-matched conda
# binary) rather than left to remotes::install_github to compile from source.
# Source-compiling rhdf5 fails against the HDF5 headers in this image
# (H5L_info2_t / H5O_token_t 'unknown type name' errors). schard depends on
# rhdf5, so it must be present before the GitHub install below.
RUN micromamba install -y -n base -c conda-forge -c bioconda \
    "r-base>=4.3.0" \
    "r-seurat>=5.0.0" \
    "r-hdf5r" \
    "bioconductor-rhdf5" \
    "r-remotes" \
    "r-tidyverse" \
    "r-optparse" \
    "r-patchwork" \
    "r-fs" \
    "r-glue" \
    "python>=3.10" \
    "scanpy>=1.9.0" \
    "squidpy>=1.3.0" \
    "matplotlib" \
    "r-yaml" \
    "r-fnn" \
    "bioconductor-ucell" \
    && micromamba clean --all --yes

# Install schard directly from GitHub (h5ad -> Seurat, reticulate-free,
# maintained; replaces SeuratDisk which is defunct against SeuratObject >=5.0.0).
# The requireNamespace guard converts a silent install failure into a hard
# build error, so a broken layer can never be cached as "successful" again.
RUN micromamba run -n base Rscript -e "\
  remotes::install_github('cellgeni/schard', upgrade = 'never'); \
  if (!requireNamespace('schard', quietly=TRUE)) stop('schard failed to install')"

ENV PATH="/opt/conda/bin:$PATH"
CMD ["/bin/bash"]
