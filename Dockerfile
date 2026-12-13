# Optional: one container with OpenFOAM v1912 + Python, for macOS or if you
# prefer Docker to WSL. Not needed on Windows/WSL or Linux.
#
#   docker build -t dc-cfd .
#   docker run --rm -it -v "$PWD":/work -w /work/01_hot_cold_aisle dc-cfd python3 run.py
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        openfoam python3-venv libosmesa6 libegl1 libgl1 libxrender1 \
    && rm -rf /var/lib/apt/lists/*
COPY requirements.txt /tmp/requirements.txt
RUN python3 -m venv /opt/venv && /opt/venv/bin/pip install --no-cache-dir -r /tmp/requirements.txt
ENV PATH=/opt/venv/bin:$PATH
