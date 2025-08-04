import os
import glob
import xml.etree.ElementTree as ET
import subprocess
import shutil

# Step 1: Read environment variables or set default
folder_in = os.getenv("IN_DIR", "/data/in_files")
folder_out = os.getenv("OUT_DIR", "/data/out_files")
date0 = os.getenv("DATE_START", None)
date1 = os.getenv("DATE_END", None)
base_dir = os.path.dirname(__file__)

# Utility to extract values from XML
def parse_xml_metadata(xml_path):
    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()

        incidence_angle = float(root.findtext(".//Incidence_Angle"))
        heading = abs(float(root.findtext(".//Heading").replace("°", "")))
        orbit_direction = root.findtext(".//Orbit_Direction")
        unit_factor = root.findtext(".//Unit")
        zone = root.findtext(".//Zone")
        sensor = root.findtext(".//Mission")
        start_date_xml = root.findtext(".//Start_Date")
        end_date_xml = root.findtext(".//End_Date")

        # Extract only the year (YYYY)
        def to_year(date_str):
            if not date_str:
                return ""
            return date_str[:4]

        start_date_xml_fmt = to_year(start_date_xml)
        end_date_xml_fmt = to_year(end_date_xml)

        return (incidence_angle, heading, orbit_direction, unit_factor, zone, sensor,
                start_date_xml_fmt, end_date_xml_fmt)
    except Exception as e:
        print(f"[ERROR] Cannot parse {xml_path}: {e}")
        return None, None, None, None, None, None, None, None

# Utility to check if a set of files exists
def files_exist(basename, exts, folder):
    return all(os.path.exists(os.path.join(folder, f"{basename}{ext}")) for ext in exts)

# Utility to remove matching files
def remove_files(basename, exts, folder):
    for ext in exts:
        path = os.path.join(folder, f"{basename}{ext}")
        if os.path.exists(path):
            os.remove(path)
            print(f"[CLEAN] Removed incomplete file: {path}")

# Save the list of files contained in the folder
original_files = os.listdir(folder_in)

# Step 2: Process each XML file
for xml_file in glob.glob(os.path.join(folder_in, "*.xml")):
    print(f"[RUN] Processing XML: {xml_file}")
    basename = os.path.splitext(os.path.basename(xml_file))[0]

    # Step 2a: Read metadata from XML
    print(f"[INFO] Extracting metadata from: {xml_file}")
    ilos, alos, orbit_dir, unit_factor, zone, sensor, start_date_xml_fmt, end_date_xml_fmt = parse_xml_metadata(xml_file)
    if not (ilos and alos and orbit_dir):
        continue

    orbit_type = "ASC" if orbit_dir.upper().startswith("A") else "DSC"

    # Step 3: Check original shapefile presence
    required_exts = [".shp", ".shx", ".dbf", ".prj"]
    if not files_exist(basename, required_exts, folder_in):
        print(f"[SKIP] Missing required shapefiles for {basename}")
        continue

    # Step 3b: Check for existing _sub files
    sub_basename = f"{basename}_sub"
    sub_complete = files_exist(sub_basename, required_exts, folder_in)

    # Step 4: Run TS_subsample
    print(f"[RUN] Subsampling {basename}")
    env = os.environ.copy()
    env.update({
        "IN_DIR": folder_in,
        "OUT_DIR": folder_out,
        "FILENAME": basename,
        "ORBIT": orbit_type,
        "ILOS": str(ilos),
        "ALOS": str(alos),
        "DATE_START": date0 or "",
        "DATE_END": date1 or "",
        "UNIT_FACTOR": unit_factor,
        "ZONE": zone,
        "SENSOR": sensor,
    })

    if sub_complete:
        print(f"[SKIP] Subsampled files already complete for {sub_basename}, skipping TS_subsample.")
    else:
        if any(os.path.exists(os.path.join(folder_in, f"{sub_basename}{ext}")) for ext in required_exts):
            print(f"[WARN] Incomplete subsampled files found for {sub_basename}, cleaning up.")
            remove_files(sub_basename, required_exts, folder_in)

        try:
            subprocess.run(["python3", os.path.join(base_dir, "TS_subsample.py")], env=env, check=True)
        except subprocess.CalledProcessError as e:
            print(f"[ERROR] Failed to run TS_subsample.py for {basename}: {e}")
            continue

    # Step 5: Backup original files
    print("[INFO] Backing up original files...")
    backup_dir = os.path.join(folder_out, f"VSM_INGV_{start_date_xml_fmt}_{end_date_xml_fmt}_original")
    os.makedirs(backup_dir, exist_ok=True)
    for ext in [".xml", ".cpg"] + required_exts:
        src = os.path.join(folder_in, f"{basename}{ext}")
        dst = os.path.join(backup_dir, f"{basename}{ext}")
        if os.path.exists(src):
            shutil.move(src, dst)
            print(f"[BACKUP] Moved {src} → {dst}")

    # Step 6: Run TS_cut
    print(f"[RUN] Cutting {basename}_sub shapefile")

    try:
        subprocess.run(["python3", os.path.join(base_dir, "TS_cut.py")], env=env, check=True)
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] Failed to run TS_cut.py for {sub_basename}: {e}")
        continue

    # Step 7: Backup subsampled files
    print("[INFO] Backing up subsampled files...")
    for ext in [".cpg", ".log", ".png", "_h.png"] + required_exts:
        src = os.path.join(folder_in, f"{basename}_sub{ext}")
        dst = os.path.join(backup_dir, f"{basename}_sub{ext}")
        if os.path.exists(src):
            shutil.move(src, dst)
            print(f"[BACKUP] Moved {src} → {dst}")
        else:
            print(f"[WARN] Subsampled file {src} not found, skipping backup.")

    # Step 8: Backup post-cut files
    print("[INFO] Backing up cut files...")
    post_cut_files = set(os.listdir(folder_in)) - set(original_files)
    for file in post_cut_files:
        src = os.path.join(folder_in, file)
        dst = os.path.join(folder_out, file)
        if os.path.exists(src) and os.path.isfile(src):
            shutil.move(src, dst)
            print(f"[BACKUP] Moved {src} → {dst}")

    print(f"[SUCCESS] Processed {basename} successfully.")