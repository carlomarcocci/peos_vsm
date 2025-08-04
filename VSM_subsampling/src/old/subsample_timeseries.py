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

2 - Define of columns for Lat, Lon, time-start, time-end

3 - Define VSM details
    i    orbit, incidence and azimuth angles
    ii   possible scale factor for data
    iii  error associated
    iv   filename

4 - Define subsampling zones and steps

Output
1 - Data file csv format with time window selected, subsampled data, UTM33 proj

2 - Log file with details

3 - Image (png) of original and subsampled data

4 - Image (png) of values histogram of the original data

5 - If VSM = True, txt file of same data, plus error and LOS in the format accepted by VSM

**Requirements**
- UTM metric
- Input files: **shp**, **csv**, or **txt**
- Specify the columns for East and North coordinates and data
- Specify steps and zones

**Results**
- Subsampled txt file
- Log file
- Plot of original and subsampled data
- Based on request, writes the VSM input file (needs LOS versors and specific data column)

_______________________________________________________________________

"""

import os
import numpy as np
import shapefile
import pandas as pd
import matplotlib.pyplot as plt
from pyproj import Transformer
from datetime import datetime
import fiona 

# Environment variables as red from xml
folder_in = os.getenv("IN_DIR", "/data/in_files")
folder_out = os.getenv("OUT_DIR", "/data/out_files")
orbit_type = os.getenv("ORBIT", "DSC")
filename = os.getenv("FILENAME", None)
filename_in = f"{filename}.shp"
date0 = os.getenv("DATE_START", None)
date1 = os.getenv("DATE_END", None)
ALOS = os.getenv("ALOS", None)
ILOS = os.getenv("ILOS", None)

ff_in = os.path.join(folder_in, filename_in)

# folder for output
os.makedirs(folder_out, exist_ok=True)

# Define orbit (uncomment one of the two)
if orbit_type == 'DSC':
    orbit = 1
else:
    orbit = -1 

# Define LOS angles
if orbit_type == 'DSC':
    if not ALOS:
        ALOS = 10.3  # ASC 10.2  DSC 10.3
    if not ILOS:
        ILOS = 34.8 # ASC 35.7   DSC 34.8
else:
    if not ALOS:
        ALOS = 10.2  # ASC 10.2  DSC 10.3
    if not ILOS:
        ILOS = 35.7 # ASC 35.7   DSC 34.8 


#___________________________________________________________

# downsampling paramters
x_focus, y_focus =  426000, 4519000

zones = [3000, 6000, 12000]
steps = [150, 300,  650]

# UTM zone
UTMzone = 33
southern_hemisphere = False


fact = 0.001 #factor for DATA

# indeces of columns of the East and North coordinates
index_x = 1
index_y = 0 

# first and last date for the time window
if orbit_type == 'DSC':
    if not date0:
        date0 = 7    # ASC   8  DSC 7
    if not date1:
        date1 = 115  # ASC 200  DSC 115
else:
    if not date0:
        date0 = 8    # ASC   8  DSC 7
    if not date1:
        date1 = 200  # ASC 200  DSC 115

# output files
filename_out = f'{filename}_{date0}_{date1}_sub'
ff_out = os.path.join(folder_out, filename_out+'.csv')
ff_log = os.path.join(folder_out, filename_out+'.log')
ff_plt = os.path.join(folder_out, filename_out+'.png')
ff_his = os.path.join(folder_out, filename_out+'_h.png')

f  = open(ff_out,'w')
f2 = open(ff_log,'w')

# Want to write the VSM style file?
VSMyn = True
#___________________________________________________________
# the following settings are used only if VSMyn = True
filename_vsm = f'S1_{orbit_type}_2017_2020_sub_VSM.txt'
# Define uncertainty associated to data (meters or m/yr, according to data)
dataerr = 0.003

# write first info in log file
f2.write('Original dataset file name: '+filename_in)
f2.write('\nZone: '+str(UTMzone)+'; Southern emisphere: '+str(southern_hemisphere))
f2.write('\nOutput filename: '+filename_out)

print('Settings defined')

### UTILITY FUNCTIONS

# === Closest date index ===
def closest_date_index(dates, target_date):
    """
    Find the index of the closest date to the target date in a list of dates.
    """
    dates = np.array(dates)
    target_date = np.array(target_date)
    idx = (np.abs(dates - target_date)).argmin()
    return idx

# === Efficient shapefile reader ===
def process_shapefile_in_chunks(shapefile_path, index_x, index_y, date0, date1,
                                 output_path, chunk_size=50000, utm_epsg="EPSG:32633"):

    print(f"\nReading shapefile in chunks ({chunk_size} rows)...")
    transformer = Transformer.from_crs("EPSG:4326", utm_epsg, always_xy=True)

    with fiona.open(shapefile_path, 'r') as src:
        schema_fields = list(src.schema['properties'].keys())
        print(schema_fields)
        total = len(src)
        print(f"Total number of shapefile records: {total}")

        # Read date range from schema fields
        date_fields = [f for f in schema_fields if f.startswith('D') and f[1:9].isdigit()]
        date_fields.sort()  # Ensure dates are sorted
        #print(f"Date fields found: {date_fields}")
        date_objects = [datetime.strptime(date, 'D%Y%m%d') for date in date_fields]
        date0_obj = datetime.strptime(date0, '%Y-%m-%d')
        date1_obj = datetime.strptime(date1, '%Y-%m-%d')

        # Find indices for the date range
        start_idx = closest_date_index(date_objects, date0_obj)
        end_idx = closest_date_index(date_objects, date1_obj)

        all_dates = schema_fields[int(start_idx)+5:int(end_idx)+6]
        coord_cols = [schema_fields[index_x], schema_fields[index_y]]
        cols_to_keep = coord_cols + all_dates

        # Writes header nel CSV di output
        with open(output_path, "w") as fout:
            fout.write("East(UTM33),North(UTM33)," + ",".join(all_dates) + "\n")

        chunk = []
        for i, feature in enumerate(src):
            props = feature['properties']
            lon = props[coord_cols[0]]
            lat = props[coord_cols[1]]
            east, north = transformer.transform(lon, lat)
            values = [props[k] for k in all_dates]
            values = [v - values[0] for v in values]
            chunk.append([east, north] + values)

            if len(chunk) >= chunk_size or i == total - 1:
                df = pd.DataFrame(chunk, columns=["East(UTM33)", "North(UTM33)"] + all_dates)
                df.to_csv(output_path, mode='a', header=False, index=False)
                chunk = []
                print(f"Wrote {i+1}/{total} records")

    print(f"Completed. File saved in: {output_path}")

#### READ INPUT FILE
ext = ff_in[-3:]

# TXT
if(ext == 'txt'):
    try:
        d_sar = np.loadtxt(ff_in)
    except:
        d_sar = np.loadtxt(ff_in,skiprows=1)
    print('\nFirst row of the selected columns for EAST NORTH DATE0 DATE1')
    print(d_sar[0,index_x],d_sar[0,index_y],d_sar[0,date0],d_sar[0,date1])
    
# CSV
if(ext == 'csv'):
    db_sar = pd.read_csv(ff_in)
    d_sar = db_sar.values
    print('First record of your csv file')
    print(db_sar.columns)
    print('\nSelected columns for EAST NORTH DATE0 DATE1')
    print(db_sar.columns[index_x],db_sar.columns[index_y],db_sar.columns[date0],db_sar.columns[date1])

if ext == 'csv' or ext == 'txt':
    # From EPSG:4326 (WGS84) to EPSG:32633 (UTM 33N)
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:32633", always_xy=True)
    
    # Transform all coordinates
    utm_coords = np.zeros((len(d_sar),2))
    for i in range(len(d_sar)):
        utm_coords[i,:] = transformer.transform(d_sar[i,index_x], d_sar[i,index_y])
    
    
    # create a smaller DataFrame with:
    # - only the data columns we want (selected time window)
    # - EPSG:32633 projection for coordinates
    # - starts from 0 at the first date
    db = db_sar.iloc[:,date0:date1+1]
    db = pd.concat([db_sar.iloc[:,index_y],db], axis=1)
    db = pd.concat([db_sar.iloc[:,index_x],db], axis=1)
    
    db = db.rename(columns={'Lon': 'East(UTM33)'})
    db = db.rename(columns={'Lat': 'North(UTM33)'})
    db.values[:,:2] = utm_coords
    for i in range(2,len(db.values[0,:])-2):
        db.values[:,i] -= db.values[:,2]
    
    #initialize DBOUT database output subsampled
    dbout = pd.DataFrame(columns=db.columns)
    
    f2.write('\n\nSelected columns for EAST NORTH DATE0 DATE1 -->')
    f2.write('\n'+str(db_sar.columns[index_x])+' '+str(db_sar.columns[index_y])+' '+str(db_sar.columns[date0])+' '+str(db_sar.columns[date1]))
    
    print('\nInput data read')
    
    # Organizing arrays of coordinates
    XX = db.values[:,0]
    YY = db.values[:,1]
    DD = db.values[:,2:]

if ext == 'shp':
    # CSV temporary path
    tmp_csv = os.path.join(folder_out, 'tmp_sar_data.csv')

    # Process shapefile and save the result in CSV format
    process_shapefile_in_chunks(ff_in, index_x, index_y, date0, date1, output_path=tmp_csv)

    # Reads the temporary CSV
    print("\nReading of the temporary csv file...")
    db = pd.read_csv(tmp_csv)

    # Remove the temporary CSV file after processing
    if os.path.exists(tmp_csv):
        os.remove(tmp_csv)
        print(f"Temporary file {tmp_csv} has been deleted.")
    else:
        print(f"Temporary file {tmp_csv} not found.")

    print('Firsts columns of the processed CSV:')
    print(db.columns)

    # Initialize the dataframe
    dbout = pd.DataFrame(columns=db.columns)

    # Log file
    f2.write('\n\nSelected columns for EAST NORTH DATE0 DATE1 -->')
    f2.write('\n' + str(db.columns[0]) + ' ' + str(db.columns[1]) + ' ' +
             str(db.columns[2]) + ' ' + str(db.columns[3]))

    print('\nInput data read')

    # Extract coordinates and data
    XX = db["East(UTM33)"].values
    YY = db["North(UTM33)"].values
    DD = db.iloc[:, 2:].values

f2.write('\n\nTotal number of original datapoints: '+str(len(XX)))
f2.write('\nFocus x_focus,y_focus: '+str(x_focus)+' '+str(y_focus))
f2.write('\nZones: '+str(zones))
f2.write('\nSteps associated: '+str(steps))

print('Rows x Columns:',np.shape(DD))

#### Subsampling
radius_int = 0.
ntot_final = 0.

for zone,step in zip(zones,steps):
    print('\nWorking at zone ',radius_int, '- ',zone,' with step =',step)
    
    kmax = int(2*zone/step)+1
    ntot = 0
    
    for k in range(kmax):
        xgrid = x_focus - zone + k*step
        for l in range(kmax):
            ygrid = y_focus - zone + l*step
            R = np.sqrt((xgrid-x_focus)**2+(ygrid-y_focus)**2)
            if(R < zone and R >= radius_int):
                cont=0
                dgrid = []
                
                for i in range(len(XX)):
                    if(abs(XX[i]-xgrid) < step/2 and abs(YY[i]-ygrid) < step/2):
                        ind = i
                        cont+=1
                        dgrid.append(DD[i])
                if(cont==1):
                    arr = np.mean(dgrid,axis=0)*fact
                    arr = np.append([XX[ind],YY[ind]],arr)
                    dbout.loc[len(dbout)] = arr
                    ntot+=1
                if(cont>1):
                    arr = np.mean(dgrid,axis=0)*fact
                    arr = np.append([xgrid,ygrid],arr)
                    dbout.loc[len(dbout)] = arr
                    ntot+=1
        
    print('\n...Found',ntot,'datapoints in this zone\n')
    ntot_final += ntot
    f2.write('\n\nFound '+str(ntot)+' datapoints in zone '+str(radius_int)+'- '+str(zone))
    radius_int = zone

print('\n...Found',int(ntot_final),' total datapoints in the downsampling')
f2.write('\n\nFound '+str(int(ntot_final))+' total datapoints iin the downsampling')

f2.close()

dbout.to_csv(ff_out, encoding='utf-8', index=False)

#### PLOT
import cartopy.crs as ccrs

dws_x, dws_y = dbout.values[:,0], dbout.values[:,1]
datasub = dbout.values[:,-1]

# Define the projection
mycrs=ccrs.UTM(zone=UTMzone, southern_hemisphere=southern_hemisphere)

fig=plt.figure(figsize=(15,10))
palette='viridis' #'RdYlBu_r'

## PANEL DATA SUBSAMPLED  ##########
ax = plt.subplot(121, projection=mycrs)
ax.coastlines(resolution='10m')
img = ax.scatter(dws_x, dws_y,5, datasub,cmap=palette)
#palette
cbar = plt.colorbar(img,orientation='horizontal')
cbar.set_label('LOS (m)')
# Get the extent of the axis
extent = ax.get_extent()
# Attempt to set the axis extent
ax.set_extent(extent, crs=mycrs)
plt.title('Subsampled Data',fontsize = 16, pad=10)

## PANEL DATA original ##########
ax = plt.subplot(122, projection=mycrs)
ax.coastlines(resolution='10m')
img = ax.scatter(XX,YY,2, DD[:,-1],cmap=palette)
#palette
cbar = plt.colorbar(img,orientation='horizontal')
cbar.set_label('LOS (m)')
# Get the extent of the axis
extent = ax.get_extent()
# Attempt to set the axis extent
ax.set_extent(extent, crs=mycrs)
plt.title('Original Data',fontsize = 16, pad=10)

plt.savefig(ff_plt)


# PLOT 2
fig=plt.figure(figsize=(20,7))

ax = plt.subplot(121)
counts, bins, patches = plt.hist(datasub, bins=30, edgecolor='black')

#for i in range(len(counts)):
#    print(f"Interval {bins[i]:.2f} - {bins[i+1]:.2f}: {int(counts[i])} value(s)")

plt.xlabel('Value')
plt.ylabel('Frequency')
plt.title('Frequency histogram subsampled data')
plt.grid(True)

ax = plt.subplot(122)
counts, bins, patches = plt.hist(DD[:,-1], bins=30, edgecolor='black')

#for i in range(len(counts)):
#    print(f"Interval {bins[i]:.2f} - {bins[i+1]:.2f}: {int(counts[i])} value(s)")

plt.xlabel('Value')
plt.ylabel('Frequency')
plt.title('Frequency histogram original data')
plt.grid(True)

plt.savefig(ff_his)

#### WRITE VSM FILE
if(VSMyn):
    # Define VSM style file for output
    ff_vsm = os.path.join(folder_out, filename_vsm)

    f3  = open(ff_vsm,'w')
    # heading output file

    txt= 'East North Data Err Losx Losy Losz\n' 
    f3.write(txt)

    print('\nWriting the VSM file:',ff_vsm)

    
    # Define columns for Easting, Northing and data (meters or m/yr) - in this case from the reading data for the plot above
    dws_x, dws_y = dbout.values[:,0], dbout.values[:,1]
    datasub = dbout.values[:,-1]

    inc_degrees = float(ILOS)
    azi_degrees = float(ALOS)

    inc = np.deg2rad(inc_degrees)
    azi = np.deg2rad(azi_degrees)

    # LOS computed
    losx = orbit*np.sin(inc)*np.cos(azi)
    losy =      -np.sin(inc)*np.sin(azi)
    losz =       np.cos(inc)

    print(('LOS versors: %9.3f %9.3f %9.3f' % (losx,losy,losz)))

    # Write VSM file
    for ind in range (len(dws_x)):
        row = "%11.1f %11.1f %12.6f %12.6f %9.3f %9.3f %9.3f\n" % (dws_x[ind],
                                                                   dws_y[ind],
                                                                   datasub[ind],
                                                                   dataerr,
                                                                   losx,losy,losz)
        f3.write(row)
    
    f3.close()    
