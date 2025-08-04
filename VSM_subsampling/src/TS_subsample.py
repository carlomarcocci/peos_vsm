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

2 - Define subsampling zones and steps

3 - Define focus in UTM projection

4 - Define columns of East and North 

Output

1 - Data file shp format and geographic projection

2 - Log file with details (metadata???)

3 - Image (png) of original and subsampled data

4 - Image (png) of values histogram of the original data

_______________________________________________________________________

"""

import os
import numpy as np
import shapefile
import pandas as pd
import matplotlib.pyplot as plt
from pyproj import CRS, Transformer
from utils.manipulate_data import get_date_column_indices, convert_dbout_to_geographic_gdf, process_shapefile_in_chunks, utm33_to_latlon, parse_unit_factor

def get_crs_from_prj(prj_path):
    with open(prj_path, 'r') as f:
        return CRS.from_wkt(f.read())

def get_utm_crs_from_point(lon, lat):
    zone = int((lon + 180) / 6) + 1
    epsg = 32600 + zone if lat >= 0 else 32700 + zone
    return CRS.from_epsg(epsg)


# path of the original file and (in case) final destination of the results
folder_in = os.getenv("IN_DIR", "/data/in_files")
filename = os.getenv("FILENAME", None)
filename_in = f"{filename}.shp"

ff_in =  os.path.join(folder_in, filename_in)

# folder for output
folder_out = folder_in

# output files
filename_out = f'{filename}_sub'
ff_shp = os.path.join(folder_out, filename_out+'.shp')
ff_log = os.path.join(folder_out, filename_out+'.log')
ff_plt = os.path.join(folder_out, filename_out+'.png')
ff_his = os.path.join(folder_out, filename_out+'_h.png')

f2 = open(ff_log,'w')

# Set dev or prd mode
rsc = os.getenv("ENV_MODE", "prd")  # 'dev' for development mode, 'prd' for production mode

#___________________________________________________________

# downsampling paramters
x_focus, y_focus =  426000, 4519000

zones = [3000, 6000, 12000]
steps = [150, 300,  650]

# Unit factor for the output values
fact = parse_unit_factor(os.getenv("UNIT_FACTOR", "mm"))

# indeces of columns of the East and North coordinates
index_x = 1
index_y = 0

#___________________________

# write first info in log file
f2.write('Original dataset file name: '+filename_in)
f2.write('\nOutput file name: '+filename_out)

print('Settings defined')


#### READ INPUT FILE
ext = ff_in[-3:]

# SHP dev mode
if(ext == 'shp') and rsc == 'dev':
    print('\nReading shp file...')
    sf = shapefile.Reader(ff_in)
    fields = [x[0] for x in sf.fields][1:]
    records = sf.records()
    db_sar = pd.DataFrame(columns=fields, data=records)
    date0, date1 = get_date_column_indices(db_sar.columns)  
    d_sar  = db_sar.values
    print('First record of your shapefile')
    print(db_sar.columns)
    print('\nSelected columns for EAST NORTH DATE0 DATE1')
    print(db_sar.columns[index_x],db_sar.columns[index_y],db_sar.columns[date0],db_sar.columns[date1])
    
    DD = d_sar[:,date0:date1]

# SHP prod mode
if ext == 'shp' and rsc == 'prd':
    print('\nReading shapefile with Fiona and temporary CSV(low RAM)...')
    fields, db_sar, d_sar, DD, date0, date1 = process_shapefile_in_chunks(ff_in)
    print('First record of your shapefile')
    print(db_sar.columns)
    print('\nSelected columns for EAST NORTH DATE0 DATE1')
    print(db_sar.columns[index_x],db_sar.columns[index_y],db_sar.columns[date0],db_sar.columns[date1])
    # Rename columns in  'East' e 'North'
    col_x = db_sar.columns[index_x]
    col_y = db_sar.columns[index_y]
    db_sar = db_sar.rename(columns={col_x: 'East', col_y: 'North'})

# Organizing arrays of coordinates
    prj_file = ff_in.replace('.shp', '.prj')
    crs_in = get_crs_from_prj(prj_file)
    # if not UTM, the geographic coordinates are projected
    if "UTM" in crs_in.name.upper():
        print(ff_in," is in UTM:", crs_in.to_string())
        crs_proj = crs_in
        XX = d_sar[:,index_x]
        YY = d_sar[:,index_y]
    else:
        print("Geographical system. Transform",ff_in," in UTM ...")
        lons, lats = d_sar[:,index_x],d_sar[:,index_y]
        lon = np.mean(lons)
        lat = np.mean(lats)
        crs_proj = get_utm_crs_from_point(lon,lat)
        transformer = Transformer.from_crs(crs_in, crs_proj, always_xy=True)
        XX,YY = transformer.transform(lons, lats)


print('Rows x Columns:',np.shape(DD))
print('\nInput data read\n')


f2.write('\n\nSelected columns for EAST NORTH DATE0 DATE1 -->')
f2.write('\n'+str(db_sar.columns[index_x])+' '+str(db_sar.columns[index_y])+' '+str(db_sar.columns[date0])+' '+str(db_sar.columns[date1]))
f2.write('\n\nTotal number of original datapoints: '+str(len(XX)))
f2.write('\nFocus x_focus,y_focus: '+str(x_focus)+' '+str(y_focus))
f2.write('\nZones: '+str(zones))
f2.write('\nSteps associated: '+str(steps))

#___________________________________________________________


#initialize DBOUT database output subsampled
dbout = pd.DataFrame(columns=db_sar.columns[date0:date1])
dbout = dbout.reindex(columns=['East','North'] + dbout.columns.tolist())
print(dbout.columns)

# Free memory
del db_sar
del d_sar

#___________________________________________________________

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

# Convert the dbout DataFrame to a GeoDataFrame with geographic coordinates
print('\nConverting dbout to geographic GeoDataFrame...')
lon_arr = []
lats_arr = []
for x, y in zip(dbout["East"], dbout["North"]):
    lat, lon = utm33_to_latlon(x, y)
    lon_arr.append(lon)
    lats_arr.append(lat)

# Update dbout with geographic coordinates
dbout["East"] = lon_arr
dbout["North"] = lats_arr

# write shapefile of subsampled data
# dbout.to_csv(ff_out, encoding='utf-8', index=False)
gdf_subsampled = convert_dbout_to_geographic_gdf(dbout, crs_proj)
ff_shp = os.path.join(folder_out, ff_shp)
gdf_subsampled.to_file(ff_shp)

#___________________________________________________________

#### PLOT
import cartopy.crs as ccrs

dws_x, dws_y = dbout.values[:,0], dbout.values[:,1]
datasub = dbout.values[:,-1]

southern_hemisphere = False
if(crs_proj.name[-1] == 'S'): southern_hemisphere = True
UTMzone = crs_proj.name[-3:-1]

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

plt.xlabel('Value')
plt.ylabel('Frequency')
plt.title('Frequency histogram subsampled data')
plt.grid(True)

ax = plt.subplot(122)
counts, bins, patches = plt.hist(DD[:,-1], bins=30, edgecolor='black')

plt.xlabel('Value')
plt.ylabel('Frequency')
plt.title('Frequency histogram original data')
plt.grid(True)

plt.savefig(ff_his)
