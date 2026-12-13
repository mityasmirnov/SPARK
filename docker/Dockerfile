# sparkprot image: docker build -f docker/Dockerfile -t ghcr.io/mityasmirnov/sparkprot:0.1.0dev .
FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
COPY pyproject.toml README.md /src/
COPY src /src/src
RUN pip install --no-cache-dir /src && rm -rf /src
