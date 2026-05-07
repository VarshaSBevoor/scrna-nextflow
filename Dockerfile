FROM python:3.11-slim

LABEL maintainer="Varsha Bevoor Shankarappa <varsha.sbevoor@gmail.com>"
LABEL description="scRNA-seq preprocessing pipeline — QC and analysis environment"
LABEL version="1.0.0"

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    libhdf5-dev \
    libz-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    git \
    wget \
    curl \
    && rm -rf /var/lib/apt/lists/*

# Python dependencies
COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

# Set working directory
WORKDIR /app

# Copy pipeline scripts
COPY bin/ /app/bin/
RUN chmod +x /app/bin/*

# Non-root user for security
RUN useradd -m -u 1000 pipeline
USER pipeline

ENV PATH="/app/bin:${PATH}"
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1
