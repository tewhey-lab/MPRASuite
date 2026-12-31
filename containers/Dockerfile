# MPRASuite image. Build from the top of the repository:
#   docker build -f containers/Dockerfile -t ghcr.io/tewhey-lab/mprasuite:2.0.0.dev0 .
#
# The first stage compiles the wheel; the second holds Python, the wheel and its dependencies, and nothing else.

FROM rust:1.90-slim-trixie AS build
RUN apt-get update \
    && apt-get install -y --no-install-recommends gcc libc6-dev zlib1g-dev python3 python3-pip \
    && pip install --no-cache-dir --break-system-packages 'maturin>=1.7,<2'
WORKDIR /src
COPY pyproject.toml README.md LICENSE ./
COPY rust rust
COPY python python
RUN rm -f python/mprasuite/_native*.so \
    && maturin build --locked --release --strip --out /wheels

FROM python:3.12-slim-trixie
# Nextflow reads memory and CPU use of a task with ps
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /wheels /wheels
# numba is the optional extra of `mprasuite barcode-model`; the rest of the suite does not need it
RUN pip install --no-cache-dir /wheels/*.whl 'numba>=0.59' \
    && rm -r /wheels \
    && mprasuite --version
CMD ["mprasuite", "--help"]
