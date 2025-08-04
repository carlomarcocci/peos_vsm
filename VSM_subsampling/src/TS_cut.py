#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr 28 16:50:24 2025

Last update May 2025


@author: Elisa Trasatti (elisa.trasatti@ingv.it)


This tool performs temporal selection and subsampling from time series 
using different steps

Input
1 - Define the input/output files

2 - Define columns of time-start, time-end

3 - Define VSM details
    i    orbit, incidence and azimuth angles
    ii   error associated
    iii  cumulated displacement or mean velocity?

Output
1 - Data file csv format with time window selected, subsampled data, geographic coordinates

2 - VSM-style shp file (also csv file)

3 - Image (png) of selected data (cumulated and mean veolocity)

4 - Metadata of VSM-style shp file (to-be-done)


_______________________________________________________________________

"""

import os
from datetime import datetime
import numpy as np
import shapefile
import pandas as pd
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from pyproj import CRS
from sklearn.linear_model import LinearRegression
from utils.manipulate_data import convert_dbout_to_geographic_gdf, closest_date_index

# path of the original file and (in case) final destination of the results
folder_in = os.getenv("IN_DIR", "/data/in_files")
orbit_type = os.getenv("ORBIT", "DSC")
filename = os.getenv("FILENAME", None)
filename_in = f"{filename}_sub.shp"
start_date_str = os.getenv("DATE_START", None)
end_date_str = os.getenv("DATE_END", None)
ALOS_env = os.getenv("ALOS", None)
ILOS_env = os.getenv("ILOS", None)
zone_env = os.getenv("ZONE", "Campi Flegrei")
sensor = os.getenv("SENSOR", "Sentinel-1")

ff_in =  os.path.join(folder_in, filename_in)

# folder for output 
folder_out = folder_in

#___________________________________________________________

# Define orbit
if orbit_type == 'DSC':
    orbit = 1
else:
    orbit = -1 

# Define LOS angles
def safe_float(val, default):
    try:
        return abs(float(val))
    except (TypeError, ValueError):
        return abs(float(default))

# Set to fallback values if environment variables are not set or invalid
ALOS = safe_float(ALOS_env, 10.2 if orbit_type != 'DSC' else 10.3)
ILOS = safe_float(ILOS_env, 35.7 if orbit_type != 'DSC' else 34.8)

def to_iso_date(date_str):
    """
    Converts a date string in 'YYYYMMDD' or 'YYYY-MM-DD' to 'YYYY-MM-DD'.
    """
    if not date_str:
        return ""
    try:
        if "-" in date_str:
            dt = datetime.strptime(date_str, "%Y-%m-%d")
        else:
            dt = datetime.strptime(date_str, "%Y%m%d")
        return dt.strftime("%Y-%m-%d")
    except Exception:
        return date_str

# Convert dates from string to datetime
start_date = datetime.strptime(to_iso_date(start_date_str), "%Y-%m-%d")
end_date   = datetime.strptime(to_iso_date(end_date_str), "%Y-%m-%d")

# Factor
fact = 1.
# Define uncertainty associated to data (meters or m/yr, according to data)
dataerr = 0.003

# Calculate velocities or not
velo_yn_env = os.getenv("VELOCITIES", "True")
velo_yn = str(velo_yn_env).lower() in ["true", "1", "yes", "y"]

#___________________________________________________________



#### READ INPUT FILE
print('\nReading shp file...')
sf = shapefile.Reader(ff_in)
fields = [x[0] for x in sf.fields][1:]
records = sf.records()
db_sar = pd.DataFrame(columns=fields, data=records)

# output files based on the dates
date_columns = [col for col in db_sar.columns if col.startswith('D') and col[1:].isdigit()]
date_values = [datetime.strptime(col[1:], "%Y%m%d") for col in date_columns]

# Chase the closest date indices
date0 = closest_date_index(date_values, start_date) + 2
date1 = closest_date_index(date_values, end_date) + 2

print('First record of your shapefile')
print(db_sar.columns)
print('\nSelected columns for DATE0 DATE1')
print(db_sar.columns[date0],db_sar.columns[date1])

date0_str = str(db_sar.columns[date0][1:])
date1_str = str(db_sar.columns[date1][1:])
if(orbit == -1): ORB = 'ASC'
else:            ORB = 'DSC'
filename_out = 'S1_'+ORB+'_'+date0_str+'_'+date1_str+'_sub'
ff_vsmshp = os.path.join(folder_out, filename_out+'_VSM.shp')
ff_shp = os.path.join(folder_out, filename_out+'.shp')
ff_plt = os.path.join(folder_out, filename_out+'.png')

#___________________________________________________________

# create a smaller DataFrame with:
# - only the data columns we want (selected time window)
dbout = db_sar.iloc[:,date0:date1+1]
dbout = dbout.subtract(dbout.iloc[:, 0], axis=0)
    
index_x = db_sar.columns.get_loc("East")
index_y = db_sar.columns.get_loc("North")
dbout = pd.concat([db_sar.iloc[:,index_y],dbout], axis=1)
dbout = pd.concat([db_sar.iloc[:,index_x],dbout], axis=1)
d_sar  = dbout.values[:,2:]


#### VSM-style FILE
'''
qui nel caso settare meglio inc_degree e azi_degree
'''
inc_degrees = ILOS
azi_degrees = ALOS

inc = np.deg2rad(inc_degrees)
azi = np.deg2rad(azi_degrees)

# LOS computed
losx = orbit*np.sin(inc)*np.cos(azi)
losy =      -np.sin(inc)*np.sin(azi)
losz =       np.cos(inc)

print(('\nLOS versors: %9.3f %9.3f %9.3f' % (losx,losy,losz)))

# Initialize VSM Dataframe
cols= ['East', 'North', 'Observed', 'Sigma', 'Coef_east', 'Coef_north', 'Coef_up'] 
dbvsm = pd.DataFrame(columns=cols)


if(velo_yn):
    # Organizing decimal year from Dyyyymmdd
    fields = dbout.columns[2:]
    ncol = len(fields)
    print(ncol)

    date = np.zeros(ncol)

    for i in range(ncol):    
        date[i] = float(fields[i][1:5])+(float(fields[i][5:7])-1)/12 + (float(fields[i][7:9])-1)/365

    # linear regression
    linear_regressor = LinearRegression()
    X = date.reshape(-1, 1)
    X = X-X[0]
    for k in range(len(d_sar[:,0])):
        Y = d_sar[k]
        linear_regressor.fit(X,Y)
        dbvsm.loc[k] = [dbout.values[k,0], dbout.values[k,1],linear_regressor.coef_[0]*fact,dataerr,losx,losy,losz]        
else:
    for k in range(len(d_sar[:,0])):
        dbvsm.loc[k] = [dbout.values[k,0], dbout.values[k,1],d_sar[k,-1]*fact,dataerr,losx,losy,losz]        

#___________________________________________________________

# Create shp files

# write shapefile of VSM-style data
w = shapefile.Writer(ff_vsmshp)
w.field("East",       "F", decimal=5)
w.field("North",      "F", decimal=5)
w.field("Observed",   "F", decimal=5)
w.field("Sigma",      "F", decimal=5)
w.field("Coef_east",  "F", decimal=3)
w.field("Coef_north", "F", decimal=3)
w.field("Coef_up",    "F", decimal=3)
for k in range(len(d_sar[:,0])):
    w.point( dbvsm.values[k,0], dbvsm.values[k,1])
    w.record(dbvsm.values[k,0], dbvsm.values[k,1],
             dbvsm.values[k,2], dbvsm.values[k,3],
             dbvsm.values[k,4], dbvsm.values[k,5],
             dbvsm.values[k,6])
w.close()

prj_file = ff_in.replace('.shp', '.prj')
with open(prj_file, 'r') as f:
    crs_proj = CRS.from_wkt(f.read())
prj_file = ff_vsmshp.replace('.shp', '.prj')
with open(prj_file, "w") as fprj:
    fprj.write(crs_proj.to_wkt(version="WKT1_GDAL"))

# write shapefile of subsampled data
gdf_subsampled = convert_dbout_to_geographic_gdf(dbout, crs_proj)
gdf_subsampled.to_file(ff_shp)

#___________________________________________________________
#### PLOT
# Define columns for Easting, Northing and data (meters or m/yr) - in this case from the reading data for the plot above
dws_x, dws_y = dbout.values[:,0], dbout.values[:,1]

datasub = dbout.values[:,-1]
velo = dbvsm.values[:,2]


# Define the projection
mycrs=ccrs.PlateCarree()

fig=plt.figure(figsize=(15,10))
palette='viridis' #'RdYlBu_r'

## PANEL DATA velocity  ##########
ax = plt.subplot(121, projection=mycrs)
ax.coastlines(resolution='10m')
img = ax.scatter(dws_x, dws_y,5, velo,cmap=palette)
#palette
cbar = plt.colorbar(img,orientation='horizontal')
cbar.set_label('LOS (m/yr)')
# Get the extent of the axis
extent = ax.get_extent()
# Attempt to set the axis extent
ax.set_extent(extent, crs=mycrs)
plt.title('Velocity',fontsize = 16, pad=10)


## PANEL DATA cumulated ##########
ax = plt.subplot(122, projection=mycrs)
ax.coastlines(resolution='10m')
img = ax.scatter(dws_x, dws_y ,5, datasub,cmap=palette)
#palette
cbar = plt.colorbar(img,orientation='horizontal')
cbar.set_label('LOS (m)')
# Get the extent of the axis
extent = ax.get_extent()
# Attempt to set the axis extent
ax.set_extent(extent, crs=mycrs)
plt.title('Cumulated',fontsize = 16, pad=10)

plt.savefig(ff_plt)

#______________________________________________________________________

import json
from datetime import datetime

measurement_type = "InSAR"
description = "This file contains subsampled ground mean velocity data of Campi Flegrei caldera (Italy)"

if(orbit == -1):
    orbit_extended = "Ascending"
    ALOS_true = 360 - ALOS 
else:
    orbit_extended = "Descending"
    ALOS_true = 180 + ALOS

if(velo_yn): value_unit = "m/yr"
else: value_unit = "m"

metadata = {
    "original_file": f"{filename}.shp",
    "displacement_data_origin": "INGV GeoSAR Laboratory with SARscape",
    "refined_file": filename_in,
    "product_format": "Shapefile",
    "feature_type": "Point",
    "file_name": filename_out+"_VSM.shp",
    "file_modification_time": datetime.utcnow().isoformat() + "Z",
    "number_of_features": len(dws_x),
    "coordinate_system": "EPSG:4326",
    "bounding_box": [
        extent[0],
        extent[2],
        extent[1],
        extent[3]
    ],
    "zone": zone_env,
    "value_unit": value_unit,
    "measurement_type": measurement_type,
    "sensor": sensor,
    "orbit_direction": orbit_extended,
    "incidence_angle": ILOS,
    "heading_angle": ALOS_true,
    "date_of_measurement_start": date0_str,
    "date_of_measurement_end": date1_str,
    "description": description,
    "variables": [
        {
            "name": "East",
            "unit": "decimal degrees",
            "description": "Geographic Longitude of sampled point"
        },
        {
            "name": "North",
            "unit": "decimal degrees",
            "description": "Geographic Latitude of sampled point"
        },
        {
            "name": "Observed",
            "unit": "m o m/yr",
            "description": "Observed displacement in LOS, positive toward the satellite"
        },
        {
            "name": "Sigma",
            "unit": "m or m/yr",
            "description": "Error associated to the observed data"
        },
        {
            "name": "Coef_east",
            "unit": "",
            "description": "East component of the LOS versor"
        },
        {
            "name": "Coef_north",
            "unit": "",
            "description": "North component of the LOS versor"
        },
        {
            "name": "Coef_up",
            "unit": "",
            "description": "Up component of the LOS versor"
        }
    ]
}

# Scrittura su file
with open(os.path.join(folder_out, filename_out+'_VSM_metadata.json'), "w") as f:
    json.dump(metadata, f, indent=2)

   

