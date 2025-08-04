import os
from pyproj import Transformer
import re
import geopandas as gpd
from shapely.geometry import Point
import fiona
import pandas as pd
import csv
import numpy as np
import tempfile

def utm33_to_latlon(x, y):
    """
    Convert UTM zone 33N (EPSG:32633) to latitude and longitude (EPSG:4326).
    """
    transformer = Transformer.from_crs("epsg:32633", "epsg:4326", always_xy=True)
    lon, lat = transformer.transform(x, y)
    return round(lat, 5), round(lon, 5)

def get_date_column_indices(columns):
    """
    Automatically identify the index range of date columns in the shapefile
    by matching names that follow the format 'DYYYYMMDD'.

    Args:
        columns (List[str]): List of column names from the shapefile.

    Returns:
        tuple: (start_index, end_index) representing the range of date columns.

    Raises:
        ValueError: If no date columns are found in the input list.
    """
    date_pattern = re.compile(r'^D\d{8}$')
    date_indices = [i for i, name in enumerate(columns) if date_pattern.match(name)]

    if not date_indices:
        raise ValueError("No date columns found with format 'DYYYYMMDD'.")

    return date_indices[0], date_indices[-1]

def closest_date_index(dates, target_date):
    """
    Find the index of the closest date to the target date in a list of dates.
    """
    dates = np.array(dates)
    target_date = np.array(target_date)
    idx = (np.abs(dates - target_date)).argmin()
    return idx

def convert_dbout_to_geographic_gdf(dbout, crs_proj):
    """
    Convert the dbout DataFrame (in UTM) into a GeoDataFrame with geographic coordinates (EPSG:4326).

    Args:
        dbout (pd.DataFrame): DataFrame with 'East' and 'North' columns in UTM.
        crs_proj (pyproj.CRS): The current CRS of the coordinates (e.g., EPSG:32633).

    Returns:
        geopandas.GeoDataFrame: GeoDataFrame with geometry in geographic projection (EPSG:4326).
    """
    # Create GeoDataFrame in UTM
    gdf_utm = gpd.GeoDataFrame(
        dbout.copy(),
        geometry=[Point(xy) for xy in zip(dbout['East'], dbout['North'])],
        crs=crs_proj)

    # Convert to geographic coordinates (EPSG:4326)
    gdf_geo = gdf_utm.to_crs("EPSG:4326")

    return gdf_geo

def process_shapefile_in_chunks(ff_in, chunk_size=50000):
    """
    Reads a shapefile in chunks, writes to a temporary CSV, loads it as DataFrame,
    and returns fields, db_sar, d_sar, DD, date0, date1 (same as dev mode).
    """

    # Read schema to get fields
    with fiona.open(ff_in, 'r') as src:
        fields = list(src.schema['properties'].keys())
        total = len(src)
        print(f"Processing {total} records in chunks of {chunk_size}...")
        # Read all features in chunks and write to temp CSV
        csv_temp = tempfile.mktemp(suffix='.csv')
        chunk = []
        for i, feature in enumerate(src):
            props = feature['properties']
            row = [props.get(col, None) for col in fields]
            chunk.append(row)
            if len(chunk) >= chunk_size or i == total - 1:
                print(f"Writing chunk ending at record {i+1}...")
                df_chunk = pd.DataFrame(chunk, columns=fields)
                df_chunk.to_csv(csv_temp, mode='a', header=(i < chunk_size), index=False)
                chunk = []

    db_sar = pd.read_csv(csv_temp)
    os.remove(csv_temp)
    d_sar = db_sar.values

    # Find date columns indices
    date0, date1 = get_date_column_indices(db_sar.columns)
    DD = d_sar[:, date0:date1]

    return fields, db_sar, d_sar, DD, date0, date1

def parse_unit_factor(unit_str, default=0.001):
    """
    Convert a unit string ('mm', 'cm', 'm', 'dm', 'km', etc.) to a float factor.
    """
    if not unit_str:
        return default
    unit_str = unit_str.strip().lower()
    if unit_str in ["mm", "millimeter", "millimetri"]:
        return 0.001
    elif unit_str in ["cm", "centimeter", "centimetri"]:
        return 0.01
    elif unit_str in ["dm", "decimeter", "decimetri"]:
        return 0.1
    elif unit_str in ["m", "meter", "metri"]:
        return 1.0
    elif unit_str in ["km", "kilometer", "chilometri"]:
        return 1000.0
    try:
        # If it's already a number (e.g., "0.001")
        return float(unit_str)
    except Exception:
        return default