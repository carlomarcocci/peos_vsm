#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VSM

   Volcanic and Seismic source Modelling

   Author:  Elisa Trasatti, elisa.trasatti@ingv.it
   Istituto Nazionale di Geofisica e Vulcanologia - Rome (Italy)

   Last update:  December 2021

   License:  E. Trasatti, covered by GNU-GPL License

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:

      * Redistributions of source code must retain the above copyright 
        notice, this list of conditions and the following disclaimer.
      * Redistributions in binary form must reproduce the above copyright 
 	    notice, this list of conditions and the following disclaimer in 
 	    the documentation and/or other materials provided with the distribution.

   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" 
   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE 
   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE 
   ARE DISCLAIMED. IN NO EVENT SHALL THE COPY RIGHT OWNER OR CONTRIBUTORS BE
   LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR 
   CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF 
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN 
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) 
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
"""

import os
import glob
import shutil
from time import strftime
import VSM

from datetime import datetime

def clean_hour(hour_str):
    # Remove ':' and keep only digits
    return hour_str.replace(":", "")

def strip_comments_from_lines(lines):
    """
    Remove comments (everything after #) from each line,
    but keep empty lines if they become empty after stripping.
    """
    result = []
    for line in lines:
        # Remove everything after '#' (if present)
        stripped = line.split("#", 1)[0].rstrip()
        # If the original line was not empty, add a newline
        if stripped or not line.strip():
            result.append(stripped + "\n")
    return result

script_dir = os.path.dirname(os.path.abspath(__file__))

# Input/output folders from environment or default
folder_in = os.getenv("IN_DIR", "/data/in_files")
folder_out = os.getenv("OUT_DIR", "/data/out_files")
vsm_input_file = os.path.join(folder_in, 'VSM_input.txt')

print("[INFO] Starting VSM process...")

# STEP 1: Check for ASC and DSC shapefiles in folder_in
print("[INFO] Looking for ASC and DSC shapefiles in input folder...")

shp_files = glob.glob(os.path.join(folder_in, "*_sub_VSM.shp"))

# Initialize matches
asc_file = dsc_file = None
asc_match = dsc_match = None

# Validate shapefiles
for shp in shp_files:
    basename = os.path.basename(shp)
    parts = basename.split('_')

    if len(parts) < 5:
        raise ValueError(f"Malformed shapefile name: '{basename}'. Expected format: orbit_orbitType_dtStart_dtEnd_sub_VSM.shp")

    orbit = parts[0]
    orbit_type = parts[1]
    dt_start = parts[2]
    dt_end = parts[3]

    # Validate date format
    try:
        start = datetime.strptime(dt_start, "%Y%m%d")
        end = datetime.strptime(dt_end, "%Y%m%d")
    except ValueError:
        raise ValueError(f"Invalid date format in filename '{basename}'. Dates must be in YYYYMMDD format.")

    if end <= start:
        raise ValueError(f"Invalid date range in filename '{basename}': dt_end must be greater than dt_start.")

    # Check for .shx, .dbf and .prj companion files
    base_no_ext = shp[:-4]
    missing_files = [ext for ext in ['.shx', '.dbf', '.prj'] if not os.path.exists(base_no_ext + ext)]
    if missing_files:
        raise FileNotFoundError(f"Missing required file(s) for '{basename}': {', '.join(missing_files)}")

    # Assign ASC or DSC
    if orbit_type == "ASC":
        if asc_file:
            raise ValueError("Multiple ASC files found. Only one ASC shapefile is allowed.")
        asc_file = os.path.abspath(shp)
        asc_match = (orbit, dt_start, dt_end)
    elif orbit_type == "DSC":
        if dsc_file:
            raise ValueError("Multiple DSC files found. Only one DSC shapefile is allowed.")
        dsc_file = os.path.abspath(shp)
        dsc_match = (orbit, dt_start, dt_end)
    else:
        raise ValueError(f"Invalid orbit type in filename '{basename}': expected 'ASC' or 'DSC', got '{orbit_type}'")

# Check if both ASC and DSC metadata files were found
asc_metadata = asc_file.replace('.shp', '_metadata.json')
dsc_metadata = dsc_file.replace('.shp', '_metadata.json')

if not os.path.exists(asc_metadata):
    raise FileNotFoundError(f"Metadata file not found for ASC: {asc_metadata}")
if not os.path.exists(dsc_metadata):
    raise FileNotFoundError(f"Metadata file not found for DSC: {dsc_metadata}")

# Final checks
if not asc_file or not dsc_file:
    raise FileNotFoundError("Both ASC and DSC shapefiles must be present and valid.")

# Use orbit from ASC (assumed to be same as DSC)
orbit = asc_match[0]

# Compute overall date range
dt_start = min(asc_match[1], dsc_match[1])
dt_end = max(asc_match[2], dsc_match[2])

print(f"[INFO] Using orbit '{orbit}', combined period {dt_start} to {dt_end}.")

# STEP 2: Ensure VSM_input.txt is ready
if not os.path.exists(vsm_input_file):
    print("[INFO] VSM_input.txt not found. Creating it from default template.")
    default_template = os.path.join(script_dir, "assets", "VSM_input_default.txt")
    if not os.path.exists(default_template):
        raise FileNotFoundError("Default template 'VSM_input_default.txt' not found in ./assets.")
    shutil.copy(default_template, vsm_input_file)  

# Modify VSM_input.txt
with open(vsm_input_file, "r") as f:
    lines = f.readlines()

# Strip comments from all lines (empty lines are preserved)
lines = strip_comments_from_lines(lines)

if len(lines) < 2:
    raise ValueError("VSM_input.txt must contain at least two lines to be modified.")

# Replace first two lines with correct paths
lines[0] = folder_out + "\n"
lines[1] = asc_file + " " + dsc_file + "\n"

with open(vsm_input_file, "w") as f:
    f.writelines(lines)

print("[INFO] VSM_input.txt is ready.")

# List of files to exclude from the generic move
exclude_files = os.listdir(folder_in)

# STEP 3: Run VSM
try:
    print("[INFO] Reading VSM settings...")
    VSM.read_VSM_settings(vsm_input_file)

    print("[INFO] Launching VSM...")
    VSM.iVSM()

    # Create and move VSM output files
    output_dir = os.path.join(folder_out, f"VSM_INGV_{dt_start}_{dt_end}_prediction")
    os.makedirs(output_dir, exist_ok=True)

    print(f"[INFO] Moving generated VSM output files to {output_dir}...")
    for file in os.listdir(folder_out):
        path = os.path.join(folder_out, file)
        if os.path.isfile(path) and file not in exclude_files and file != os.path.basename(output_dir):
            dst = os.path.join(output_dir, file)
            shutil.move(path, dst)
            print(f"[BACKUP] Moved {path} → {dst}")

    # Move the VSM_input.txt file
    print("[INFO] Moving VSM_input.txt to output folder...")
    shutil.move(vsm_input_file, os.path.join(output_dir, "VSM_input.txt"))

    # Create and move shapefile inputs to subfolder
    sub_dir = os.path.join(folder_out, f"VSM_INGV_{dt_start}_{dt_end}_residual")
    os.makedirs(sub_dir, exist_ok=True)

    print(f"[INFO] Moving ASC and DSC input shapefiles to {sub_dir}...")
    for shp in [asc_file, dsc_file]:
        base = shp[:-4]
        for ext in ['.shp', '.shx', '.dbf', '.prj', '.cpg']:
            file_path = base + ext
            if os.path.exists(file_path):
                dst = os.path.join(sub_dir, os.path.basename(file_path))
                shutil.move(file_path, dst)
                print(f"[BACKUP] Moved {file_path} → {dst}")

    # Move metadata files
    print(f"[INFO] Moving ASC and DSC metadata files to {sub_dir}...")
    for metadata in [asc_metadata, dsc_metadata]:
        if os.path.exists(metadata):
            shutil.move(metadata, os.path.join(sub_dir, os.path.basename(metadata)))

    # Move all shapefiles with pattern *_sub.*
    pattern = os.path.join(folder_in, "*_sub.*")
    for file_path in glob.glob(pattern):
        if os.path.isfile(file_path):
            dst = os.path.join(sub_dir, os.path.basename(file_path))
            shutil.move(file_path, dst)
            print(f"[BACKUP] Moved {file_path} → {dst}")

    # Clean up input folder
    print(f"[INFO] Cleaning up all files in {folder_in}...")
    for file in os.listdir(folder_in):
        file_path = os.path.join(folder_in, file)
        if os.path.isfile(file_path):
            os.remove(file_path)

    print("[SUCCESS] VSM process completed successfully.")

except Exception as e:
    print(f"[ERROR] An error occurred during the VSM process: {e}")
    raise

# STEP 4: Run utils.shapefile_processor to create PEOS shapefiles
if os.getenv("PEOS", "true").lower() == "true":

    from utils.shapefile_processor import ShapefilePEOSProcessor
    from utils.extract_naming import find_source_component, extract_years_range

    # Access a metadata file to get the position
    metadata_file = os.path.join(sub_dir, f"{os.path.basename(asc_file)[:-4]}_metadata.json")
    if not os.path.exists(metadata_file):
        raise FileNotFoundError(f"Metadata file not found: {metadata_file}")

    import json

    with open(metadata_file, 'r') as f:
        metadata = json.load(f)
        position = metadata.get("zone", "Campi Flegrei")  # Default to "Campi Flegrei" if not found
        # Normalize position: lowercase and replace spaces with underscores
        position = position.lower().replace(" ", "_")
        # Extract original years from the original file name
        date_range = extract_years_range(metadata.get("original_file"))


    # Take the geojson name for the source
    source_component, source_number = find_source_component(output_dir)

    # Move geoJSON file from output to source folder
    print(f"[INFO] Moving geoJSON files to source folder...")
    source_dir = os.path.join(folder_out, f"VSM_INGV_{dt_start}_{dt_end}_source")
    os.makedirs(source_dir, exist_ok=True)
    for file in os.listdir(output_dir):
        if file.endswith('.geojson'):
            src = os.path.join(output_dir, file)
            dst = os.path.join(source_dir, file)
            shutil.move(src, dst)
            print(f"[BACKUP] Moved {src} → {dst}")
    
    # Processing VSM output files
    print(f"[INFO] Creating PEOS shapefiles for VSM output...")    
    processor = ShapefilePEOSProcessor(
        input_dir=output_dir,
        time_start=datetime.strptime(dt_start, "%Y%m%d"),
        time_end=datetime.strptime(dt_end, "%Y%m%d"),
        hour_start="00:00:00",
        hour_end="23:59:59",
        source=source_component,
        position=position
    )
    
    try:
        processor.process()
    except Exception as e:
        print(f"[ERROR] Failed to create PEOS shapefiles for prediction files: {e}")

    # Rename the 3D geojson file to match the source component
    if source_number > 1:
        geojson_file = os.path.join(source_dir, f"source1_{source_component}_3D.geojson")
    elif source_number == 1:
        geojson_file = os.path.join(source_dir, f"source_{source_component}_3D.geojson")
    if os.path.exists(geojson_file):
        start_datetime_str = f"{dt_start}{clean_hour('00:00:00')}"
        end_datetime_str = f"{dt_end}{clean_hour('23:59:59')}"
        new_geojson_file = os.path.join(
            source_dir,
            f"{start_datetime_str}_{end_datetime_str}_{source_component}_{position}.geojson"
        )
        os.rename(geojson_file, new_geojson_file)
        print(f"[INFO] Renamed {geojson_file} to {new_geojson_file}")
    else:
        print(f"[ERROR] 3D geoJSON file not found: {geojson_file}")

    # Processing residual files
    print("[INFO] Creating PEOS shapefiles for residual files...")
    processor.input_dir = sub_dir
    
    try:
        processor.process()
    except Exception as e:
        print(f"[ERROR] Failed to create PEOS shapefiles for residual files: {e}")

    # Processing original files
    if date_range:
        orig_dir_name = f"VSM_INGV_{date_range[0]}_{date_range[1]}_original"
        orig_dirs = [
            os.path.join(folder_in, orig_dir_name),
            os.path.join(folder_out, orig_dir_name)
        ]
        for orig_dir in orig_dirs:
            if os.path.isdir(orig_dir):
                print(f"[INFO] Creating PEOS shapefiles for original files in {orig_dir}...")
                processor.input_dir = orig_dir
                try:
                    processor.process()
                except Exception as e:
                    print(f"[ERROR] Failed to create PEOS shapefiles for original files in {orig_dir}: {e}") 

    print("[INFO] PEOS creation completed successfully.")       

else:
    print("[INFO] PEOS creation skipped as per environment variable setting.")