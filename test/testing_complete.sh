#!/bin/bash

set -e  # Exit immediately if a command exits with a non-zero status
set -u  # Treat unset variables as an error
set -o pipefail  # Catch failures in piped commands

# Parameters
DATE_START="20200101"
DATE_END="20220101"
INPUT_DIR="/data/test/VSM_input"
OUTPUT_DIR="/data/test/VSM_output"

# Resolve the base directory of the project
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

echo "[INFO] Base directory: $BASE_DIR"

# Step 1: Build Docker images
echo "[BUILD] Building Docker image: vsm-sub"
docker build -t vsm-sub "$BASE_DIR/VSM_subsampling"

echo "[BUILD] Building Docker image: vsm-app"
docker build -t vsm-app "$BASE_DIR/VSM_mogi"

# Step 2: Run the subsampling container
echo "[RUN] Running subsampling process"
docker run --rm \
  -v "$INPUT_DIR:/data/in_files" \
  -v "$OUTPUT_DIR:/data/out_files" \
  -e DATE_START="$DATE_START" \
  -e DATE_END="$DATE_END" \
  vsm-sub

# Step 3: Run the VSM process
echo "[RUN] Running VSM processing"
docker run --rm \
  -v "$OUTPUT_DIR:/data/in_files" \
  -e OUT_DIR="/data/in_files" \
  vsm-app

echo "[DONE] Full test completed successfully."

