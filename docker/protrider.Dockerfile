# PROTRIDER image (CPU) from the pinned fork commit:
# docker build -f docker/protrider.Dockerfile -t ghcr.io/mityasmirnov/protrider:1f5ded2 docker
FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends git procps && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --timeout 120 --retries 10 torch --index-url https://download.pytorch.org/whl/cpu \
 && pip install --no-cache-dir --timeout 120 --retries 10 "protrider @ git+https://github.com/mityasmirnov/PROTRIDER@1f5ded2f981477f0f077b8557c34d00959dff550"
