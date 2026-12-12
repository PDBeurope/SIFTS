FROM mambaorg/micromamba:2.4.0 AS build

# setuptools-scm cannot read the version without .git, so CI passes it in.
ARG VERSION=0.0.0

WORKDIR /tmp/sifts

# Install the locked runtime environment.
COPY --chown=$MAMBA_USER:$MAMBA_USER conda-lock.yml ./
RUN micromamba install --yes --name base --file conda-lock.yml \
 && micromamba clean --all --yes

# Install pdbe_sifts.
COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml README.md LICENSE.md ./
COPY --chown=$MAMBA_USER:$MAMBA_USER src ./src
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN SETUPTOOLS_SCM_PRETEND_VERSION=${VERSION} \
    pip install --no-deps --no-build-isolation --no-cache-dir .

# Use the same Debian release as the micromamba image, so the environment finds
# a compatible glibc.
FROM debian:trixie-slim

COPY --from=build /opt/conda /opt/conda
ENV PATH=/opt/conda/bin:$PATH

# Run as a non-privileged user.
RUN useradd --create-home --uid 10001 sifts \
 && mkdir -p /data && chown sifts:sifts /data
USER sifts

# pdbe_sifts keeps its data, cache and database under BASE_DIR/.sifts, which
# defaults to the working directory. Mount a volume here to keep them.
WORKDIR /data
VOLUME /data

CMD ["pdbe_sifts", "--help"]
