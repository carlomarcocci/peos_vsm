# Base image
FROM python:3.11-slim

# Metadata
LABEL maintainer="Massimo Viola <massimo.viola@ingv.it>" \
      version="1.0.0" \
      description="Container for the execution of the subsampling procedure to preapare file for VSM model"

# Set working directory
WORKDIR /src

# Set Python unbuffered mode
ENV PYTHONUNBUFFERED=1

# Copy requirements file
COPY requirements.txt .

# Install system dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        libproj-dev \
        proj-data \
        proj-bin \
        libgeos-dev \
        libglib2.0-0 \
        libgdal-dev \
        libfreetype6-dev \
        pkg-config \
        git \
        && rm -rf /var/lib/apt/lists/*

# Install Python dependencies
RUN pip install --upgrade pip && \
    pip install --no-cache-dir -r requirements.txt

# Set default environment variables (can be sovrascritte a runtime)
ENV IN_DIR=/data/in_files
ENV OUT_DIR=/data/out_files

# Create input/output directories (se non montati come volumi)
RUN mkdir -p "$IN_DIR" "$OUT_DIR"

# Copy the application code
COPY src/ ./subsampling_VSM/

# Set default command
CMD ["python3", "subsampling_VSM/subsampling_init.py"]

