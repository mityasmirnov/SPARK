# PROTRIDER image (CPU) from a pinned fork commit (full sha; tag = first 7 characters):
# docker build -f docker/protrider.Dockerfile --build-arg PROTRIDER_COMMIT=<sha> -t ghcr.io/mityasmirnov/protrider:<sha7> docker
FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
ARG PROTRIDER_COMMIT=1f5ded2f981477f0f077b8557c34d00959dff550
RUN apt-get update && apt-get install -y --no-install-recommends git procps && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --timeout 120 --retries 10 torch --index-url https://download.pytorch.org/whl/cpu \
 && pip install --no-cache-dir --timeout 120 --retries 10 "protrider @ git+https://github.com/mityasmirnov/PROTRIDER@${PROTRIDER_COMMIT}"
# non-root container users: numba / matplotlib caches must be writable (umap import fails otherwise)
ENV NUMBA_CACHE_DIR=/tmp/numba MPLCONFIGDIR=/tmp
