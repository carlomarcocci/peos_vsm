#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VSM - Version 2.0

   Volcanic and Seismic source Modelling
   
   Differences from VSM 1.0
       - without the GUI
       - accepts only geodetic data and metadata
       - produces event/data/source metadata

   Author:  Elisa Trasatti, elisa.trasatti@ingv.it
   Istituto Nazionale di Geofisica e Vulcanologia - Rome (Italy)

   Created:      2007 
   Last update:  July 2025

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

#import sys
#sys.path.append('path-to-VSM-folder')
import VSM_search as NAsearch
import VSM_forward as forward
import VSM_utilities as utilities

import numpy as np
np.random.seed(42)
import pandas as pd
import shapefile
from pyproj import CRS, Transformer
import geojson
from geojson import dump
import json
from collections import OrderedDict

import datetime

from matplotlib import pyplot as plt
from matplotlib import rcParams
import corner
import emcee
# Import to generate the 3D GeoJSON
from utils.generate_geojson import generate_ellipsoid_cubed_sphere, export_geojson_3d_latlon, latlon_to_utm33, rotate_points


rcParams['pdf.fonttype'] = 42
rcParams['ps.fonttype'] = 42
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams["font.sans-serif"] = ['Calibri'] + plt.rcParams['font.sans-serif']
plt.rcParams.update({'font.size':14})

# -----------------------------------------------------------------------------
# INPUT DATA

ff_sar = []
ff_sar.append('None')
ff_gps = 'None'
ff_lev = 'None'
ff_edm = 'None'
ff_tlt = 'None'
ff_srn = 'None'
inverted_dataset = []
inverted_sources = []

n_sources = 0
mysources = []
okada_mode = np.full(10,None)
bounds = []
labels = []
parflag = []
bounds_true = []
labels_true = []

# CRS geographic (WGS84)
crs_lonlat = CRS.from_epsg(4326)

def get_crs_from_prj(prj_path):
    with open(prj_path, 'r') as f:
        return CRS.from_wkt(f.read())

def get_utm_crs_from_point(lon, lat):
    zone = int((lon + 180) / 6) + 1
    epsg = 32600 + zone if lat >= 0 else 32700 + zone
    return CRS.from_epsg(epsg)

def utm_to_lonlat(x, y,crs_utm_in):
    """
    Convert UTM (EPSG:32abc or 33abc) to latitude and longitude (EPSG:4326)
    """
    transformer = Transformer.from_crs(crs_utm_in, crs_lonlat, always_xy=True)
    lon, lat = transformer.transform(x, y)
    return lon, lat

def lonlat_to_utm(lon, lat,crs_utm_out):
    """
    Convert latitude and longitude (EPSG:4326) to UTM (EPSG:32abc or 33abc)
    """
    transformer = Transformer.from_crs(crs_lonlat, crs_utm_out, always_xy=True)
    x, y = transformer.transform(lon, lat)
    return x, y

def read_elast(mm,nn):
    global mu,ni
    mu = float(mm)
    ni = float(nn)

def read_Okada_mode(a):
    okada_mode[n_sources] = a

def read_optim(ch,sa,it,re):
    global ch_opt, samp1, samp2,samp3
    ch_opt = int(ch)
    if(ch_opt != 0 and ch_opt != 1):
            print('\nError! Inversion tool can be NA (choice 0) or BI (choice 1)')
            print('Setting the inversion tool to NA')
            ch_opt = 0
    
    samp1  = int(sa)
    samp3  = int(it)
    if(re != None):
        samp2  = int(re)
    else:
        if(ch_opt==0): samp2 = int(samp1/2)
        if(ch_opt==1): samp2 = 15 # bin dimension

def read_params(m1,m2,opt):
    global labels, bounds,parflag
    global bounds_true, labels_true
    global n_sources
    n_sources += 1
    
    mysources.append(source_info(opt))
    ll = mysources[n_sources-1]['param_l']
            
    if(n_sources == 1): labels += ll
    else: labels+= [l+'_'+str(n_sources) for l in ll]
    
    for i_param in range(mysources[n_sources-1]['param_n']):
        min_val = float(m1[i_param])
        max_val = float(m2[i_param])
        if(labels[i_param] == 'depth' and (max_val < 0. or min_val < 0)):
            print('\nError! Depths are considered positive!')
            print('Considering depth positive for you!')
            if(max_val < 0.):
                max_val = -max_val
            if(min_val < 0.):
                min_val = -min_val
        if(max_val < min_val):
            print('\nError! Max value smaller than min value for parameter:',labels[i_param])
            print('Switching max and min values for you!')
            app     = max_val
            max_val = min_val
            min_val = app
        
        bb = (min_val,max_val)
        bounds.append(bb)
       
        if(min_val != max_val):
            parflag.append(True)
            bounds_true.append(bounds[-1])
            labels_true.append(labels[len(bounds)-1])
        else:
            parflag.append(False)

def read_plot(brn_in):
    global plotyn,nskip
    plotyn= True
    nskip = int(brn_in)
    if(nskip == -1): plotyn = False
        
def read_shapefile(shp_path):
	sf = shapefile.Reader(shp_path)
	fields = [x[0] for x in sf.fields][1:]
	records = sf.records()
	df = pd.DataFrame(columns=fields, data=records)
	return df

def read_weights(s,g,l,e,t,r):
    global w_sar,w_gps,w_lev,w_edm,w_tlt,w_srn
    w_sar = float(s)
    w_gps = float(g)
    w_lev = float(l)
    w_edm = float(e)
    w_tlt = float(t)
    w_srn = float(r)
    
    if(ff_sar[0] == 'None' or ff_sar[0] == ''): w_sar = 0.
    if(ff_gps == 'None'): w_gps = 0.
    if(ff_lev == 'None'): w_lev = 0.
    if(ff_edm == 'None'): w_edm = 0.
    if(ff_tlt == 'None'): w_tlt = 0.
    if(ff_srn == 'None'): w_srn = 0.
    
    if((ff_sar[0] != 'None' and ff_sar[0] != '') and w_sar == 0.): w_sar = 1.
    if(ff_gps != 'None' and w_gps == 0.): w_gps = 1.
    if(ff_lev != 'None' and w_lev == 0.): w_lev = 1.
    if(ff_edm != 'None' and w_edm == 0.): w_edm = 1.
    if(ff_tlt != 'None' and w_tlt == 0.): w_tlt = 1.
    if(ff_srn != 'None' and w_srn == 0.): w_srn = 1.
    
    w_tot = w_sar + w_gps + w_lev + w_edm + w_tlt + w_srn
    w_sar /= w_tot
    w_gps /= w_tot
    w_lev /= w_tot
    w_edm /= w_tot
    w_tlt /= w_tot
    w_srn /= w_tot
    
def read_data():
    global datetime_start
    
    datetime_start = str(datetime.datetime.now())
    print('\nReading data...')
    if(ff_sar[0] !='None'):
        global X_sar, Y_sar, data_sar, err_sar, los_sar,n_sar
        global crs_utm
        
        n_sar    = []
        X_sar    = []
        Y_sar    = []
        data_sar = []
        err_sar  = []
        los_sar  = []
        n_index  = 0
        
        for i in range(len(ff_sar)):
            inverted_dataset.append(ff_sar[i])
            ext = ff_sar[i][-3:]
            if(ext == 'txt'):
                try:
                    d_sar = np.loadtxt(ff_sar[i])
                except:
                    d_sar = np.loadtxt(ff_sar[i],skiprows=1)
            if(ext == 'csv'):
                db_sar = pd.read_csv(ff_sar[i])
                d_sar = db_sar.values
            if(ext == 'shp'):

                db_sar = read_shapefile(ff_sar[i])
                d_sar  = db_sar.values
                prj_file = ff_sar[i].replace('.shp', '.prj')
                crs_in = get_crs_from_prj(prj_file)
                
                index_x = db_sar.columns.get_loc("East")
                index_y = db_sar.columns.get_loc("North")
                index_d = db_sar.columns.get_loc("Observed")
                index_e = db_sar.columns.get_loc("Sigma")
                index_l = db_sar.columns.get_loc("Coef_east")
                
                # if not UTM, the geographycal coordinates are projected
                if "UTM" in crs_in.name.upper():
                    print(ff_sar[i]," is in UTM:", crs_in.to_string())
                    print("The corresponding dataset product will be in geographical coordinates WGS84")
                    crs_utm = crs_in
                elif "WGS 84" in crs_in.name.upper():
                    print("Geographical system. Transform",ff_sar[i]," in UTM ...")
                    lons, lats = d_sar[:,index_x],d_sar[:,index_y]
                    lon = np.mean(lons)
                    lat = np.mean(lats)
                    crs_utm = get_utm_crs_from_point(lon,lat)
                    d_sar[:,index_x],d_sar[:,index_y] = lonlat_to_utm(lons, lats,crs_utm)
                else:
                    print("Unknown coordinate system for ",ff_sar[i])
                    raise RuntimeError("Unable to handle error")
 
            n_sar.append(len(d_sar))
            print('Found ', n_sar[i], 'InSAR data in dataset #',i+1)
            X_sar[n_index:n_sar[i]+n_index]    = d_sar[:,index_x]
            Y_sar[n_index:n_sar[i]+n_index]    = d_sar[:,index_y]
            data_sar[n_index:n_sar[i]+n_index] = d_sar[:,index_d]
            err_sar[n_index:n_sar[i]+n_index]  = d_sar[:,index_e]
            los_sar[n_index:n_sar[i]+n_index]  = d_sar[:,index_l:index_l+3]
            n_index += n_sar[i]
        X_sar = np.array(X_sar)
        Y_sar = np.array(Y_sar)
        data_sar = np.array(data_sar)
        err_sar = np.array(err_sar)
        los_sar = np.array(los_sar)
        
    if(ff_gps!='None'):
        inverted_dataset.append(ff_gps)
        ext = ff_gps[-3:]
        if(ext == 'txt'):
            try:
                d_gps = np.loadtxt(ff_gps)
            except:
                d_gps = np.loadtxt(ff_gps,skiprows=1)
        if(ext == 'csv'):
            db_gps = pd.read_csv(ff_gps)
            d_gps = db_gps.values
        if(ext == 'shp'):
            db_gps = read_shapefile(ff_gps)
            d_gps  = db_gps.values
            
        global X_gps, Y_gps, data_gps, err_gps
        X_gps    = d_gps[:,0]
        Y_gps    = d_gps[:,1]
        if(d_gps[0,4] == -9999):
            data_gps = d_gps[:,2:4]
            err_gps  = d_gps[:,5:7]
        else:
            data_gps = d_gps[:,2:5]
            err_gps  = d_gps[:,5:8]
        print('Found ', len(X_gps), 'GPS data')
        
    if(ff_lev!='None'):
        ext = ff_lev[-3:]
        inverted_dataset.append(ff_lev)
        if(ext == 'txt'):
            try:
                d_lev = np.loadtxt(ff_lev)
            except:
                d_lev = np.loadtxt(ff_lev,skiprows=1)
        if(ext == 'csv'):
            db_lev = pd.read_csv(ff_lev)
            d_lev = db_lev.values
        if(ext == 'shp'):
            db_lev = read_shapefile(ff_lev)
            d_lev  = db_lev.values

        global X_lev, Y_lev, data_lev, err_lev
        X_lev    = d_lev[:,0]
        Y_lev    = d_lev[:,1]
        data_lev = d_lev[:,2]
        err_lev  = d_lev[:,3]
        print('Found ', len(X_lev), 'Levelling data')
    
    if(ff_edm!='None'):
        inverted_dataset.append(ff_edm)
        ext = ff_edm[-3:]
        if(ext == 'txt'):
            try:
                d_edm = np.loadtxt(ff_edm)
            except:
                d_edm = np.loadtxt(ff_edm,skiprows=1)
        if(ext == 'csv'):
            db_edm = pd.read_csv(ff_edm)
            d_edm = db_edm.values
        if(ext == 'shp'):
            db_edm = read_shapefile(ff_edm)
            d_edm  = db_edm.values

        global X_edm, Y_edm, data_edm, err_edm
        X_edm      = np.zeros((len(d_edm),2))
        Y_edm      = np.zeros((len(d_edm),2))
        X_edm[:,0] = d_edm[:,0]
        X_edm[:,1] = d_edm[:,2]
        Y_edm[:,0] = d_edm[:,1]
        Y_edm[:,1] = d_edm[:,3]
        data_edm   = d_edm[:,4]
        err_edm    = d_edm[:,5]
        print('Found ', len(X_edm), 'EDM data')

    if(ff_tlt!='None'):
        inverted_dataset.append(ff_tlt)
        ext = ff_tlt[-3:]
        if(ext == 'txt'):
            try:
                d_tlt = np.loadtxt(ff_tlt)
            except:
                d_tlt = np.loadtxt(ff_tlt,skiprows=1)
        if(ext == 'csv'):
            db_tlt = pd.read_csv(ff_tlt)
            d_tlt = db_tlt.values
        if(ext == 'shp'):
            db_tlt = read_shapefile(ff_tlt)
            d_tlt  = db_tlt.values

        global X_tlt, Y_tlt, data_tlt, err_tlt
        X_tlt    = d_tlt[:,0]
        Y_tlt    = d_tlt[:,1]
        data_tlt = d_tlt[:,2:4]
        err_tlt  = d_tlt[:,4:6]
        print('Found ', len(X_tlt), 'TILT data')

    if(ff_srn!='None'):
        inverted_dataset.append(ff_srn)
        ext = ff_srn[-3:]
        if(ext == 'txt'):
            try:
                d_srn = np.loadtxt(ff_srn)
            except:
                d_srn = np.loadtxt(ff_srn,skiprows=1)
        if(ext == 'csv'):
            db_srn = pd.read_csv(ff_srn)
            d_srn = db_srn.values
        if(ext == 'shp'):
            db_srn = read_shapefile(ff_srn)
            d_srn  = db_srn.values

        global X_srn, Y_srn, data_srn, err_srn
        X_srn    = d_srn[:,0]
        Y_srn    = d_srn[:,1]
        data_srn = d_srn[:,2]
        err_srn  = d_srn[:,3]
        print('Found ', len(X_srn), 'STRAIN data')
        
def source_info(argument):
    mogi = dict(index = 0,
                name  = 'Sphere - Point Source',
                param_n = 4,
                param_l = ['CoordE','CoordN','Depth_m','DV_m3'],
                model_reference = "Mogi, K. (1958), Bull. Earth Res. Inst. 36, 99-134"
                )
    mctg = dict(index = 1,
                name  = 'Sphere - Finite Volume',
                param_n = 5,
                param_l = ['CoordE','CoordN','Depth_m','Radius_m','DP_mu'],
                model_reference = "McTigue, D.F. (1987), J. Geophys. Res. 92, 12931-12940"
                )
    fial = dict(index = 2,
                name  = 'Penny-shaped Crack',
                param_n = 5,
                param_l = ['CoordE','CoordN','Depth_m','Radius_m','DP_mu'],
                model_reference = "Fialko, Y. et al. (2001), Geophys. J. Int. 146(1), 181-190"
                )
    yang = dict(index = 3,
                name  = 'Spheroid',
                param_n = 8,
                param_l = ['CoordE','CoordN','Depth_m','S_axis_max','Ratio','DP_mu','Strike_d','Dip_d'],
                model_reference = "Yang, X. et al. (1988), J. Geophys. Res. 93, 4249-4257"
                )
    davi = dict(index = 4,
                name  = 'Moment Tensor',
                param_n = 9,
                param_l = ['CoordE','CoordN','Depth_m','Pxx','Pyy','Pzz','Pxy','Pyz','Pzx'],
                model_reference = "Davis, P.M. (1986), J. Geophys. Res. 91, 7429-7438"
                )
    okad = dict(index = 5,
                name  = 'Rectangular Dislocation',
                param_n = 10,
                param_l = ['xtlc','ytlc','Top_d_m','Length_m','Width_m','Strike_d','Dip_d','Param1','Param2','Opening_m'],
                model_reference = "Okada, Y. (1985), B. Seismol. Soc. Am. 75, 1135-1154"
                )
    sources = {
        0: mogi,
        1: mctg,
        2: fial,
        3: yang,
        4: davi,
        5: okad
    }
    source_choice  = sources.get(argument)
    return source_choice
    
def read_VSM_settings(VSM_settings_name):
    global fold_inout, inversion_id
    global ff_gps, ff_lev, ff_edm,ff_tlt,ff_srn
    
    print('\n\n*******************************************************************************')
    print('\n                   VSM exectution begins')
    print('\nStart reading settings of VSM from input file -->')
    print(VSM_settings_name,'\n')
    print('Data -->')
    
    with open(VSM_settings_name, 'r') as reader:
    # Read and print the entire input file line by line
        line = reader.readline()
        fold_inout = line.split()[0]
        inversion_id = os.path.basename(fold_inout)
        line = reader.readline()
        try:
            ff_sar[0] = line.split()[0]
            if(ff_sar!='None'): print('InSAR data file #',1,ff_sar[0])
        except:
            pass
        for i in range(1,10):
            try:
                ff_sar.append(line.split()[i])
                print('SAR data file #',i+1,ff_sar[i])
            except:
                break
        
        line = reader.readline()
        try:
            ff_gps = line.split()[0]
            if(ff_gps!='None'): print('GNSS data file', ff_gps)
        except:
            pass
        
        line = reader.readline()
        try:
            ff_lev = line.split()[0]
            if(ff_lev!='None'): print('Levelling data file', ff_lev)
        except:
            pass
        
        line = reader.readline()
        try:
            ff_edm = line.split()[0]
            if(ff_edm!='None'): print('EDM data file', ff_edm)
        except:
            pass
 
        line = reader.readline()
        try:
            ff_tlt = line.split()[0]
            if(ff_tlt!='None'): print('Tilt data file', ff_tlt)
        except:
            pass
        
        line = reader.readline()
        try:
            ff_srn = line.split()[0]
            if(ff_srn!='None'): print('Strain data file', ff_srn)
        except:
            pass
            
        line = reader.readline()
        s = line.split()[0]
        line = reader.readline()
        g = line.split()[0]
        line = reader.readline()
        l = line.split()[0]
        line = reader.readline()
        e = line.split()[0]
        line = reader.readline()
        t = line.split()[0]
        line = reader.readline()
        r = line.split()[0]
        read_weights(s,g,l,e,t,r)
 
        line = reader.readline()
        m = line.split()[0]
        line = reader.readline()
        n = line.split()[0]
        read_elast(m,n)
      
        line = reader.readline()
        ns = int(line.split()[0])

        for i_sources in range(ns):
            line = reader.readline()
            
            option = int(line.split()[0])
            curr_source = source_info(option)
            if(option == 5):
                okada_mode[i_sources] = line.split()[1]
                print('\nSource',i_sources+1,'considered -->\n',curr_source['name'],'with mode',okada_mode[i_sources])
            else:
                print('\nSource',i_sources+1,'considered -->\n',curr_source['name'])
            
            m1=np.zeros(curr_source['param_n'])
            m2=np.zeros(curr_source['param_n'])
            for i_param in range(curr_source['param_n']):
                line = reader.readline()
                m1[i_param] = line.split()[0]
                m2[i_param] = line.split()[1]
            read_params(m1,m2,option)
        
        print('\nThere are', len(parflag),'total free parameters')
        parreal = (np.array(parflag)).sum()
        print('Parameters actually inverted --> ',parreal)
        if(parreal == 1): print('Note that with 1 parameter the 2D marginals won\'t be computed')
        for i in range(len(parflag)):
            if(parflag[i]):
                print(labels[i],bounds[i])
        
        # inversion tool
        line = reader.readline()
        ch   = line.split()[0]
        line = reader.readline()
        sa   = line.split()[0]
        try:
            re   = line.split()[1]
        except:
            re = None
        line = reader.readline()
        it   = line.split()[0]
        read_optim(ch,sa,it,re)
        if(ch_opt==0):
            print('\nInversion tool chosen --> NEIGHBOURHOOD ALGORITHM')
            print('N. of samples: ',samp1, 'N. of re-samples',samp2)
            print('N. of iterations: ',samp3)
            
        if(ch_opt==1):
            print('\nInversion tool chosen --> BAYESIAN INFERENCE')
            print('N. of random walks: ',samp1)
            print('N. of steps: ',samp3)
            if(parreal == 0):
                print('\nUse the Neighbourhhod Algorithm to compute forward models with zero free parameters')
        
        # plot
        try:
            line = reader.readline()
            bo = line.split()[0]
            if(bo.lower() == 'y'): bo = line.split()[1]
        except:
            bo = 2000
        read_plot(bo)
        if(nskip != -1):
            print('\nNumber of burn-in samples for the plots -->',bo,'\n\n')
        else:
            print('\nNo plots this time\n\n')
        
    reader.close()
    
    return

def iVSM():
    read_data()
    print('\nOutput folder is -->\n',fold_inout)
    print('\n                    All input read')
    print('\n*******************************************************************************')
    
    if(ch_opt == 0): my_nei_alg(samp1,samp2,samp3)
    if(ch_opt == 1): my_bay_alg(samp1,samp2,samp3)


# -----------------------------------------------------------------------------
#               DATA INVERSION
# NEIGHBOURHOOD ALGORITHM or BAYESIAN INFERENCE

def synth(params):
    global synth_sar, synth_gps, synth_lev, synth_edm, synth_tlt, synth_srn
        
    if ff_sar[0]!='None': synth_sar = np.zeros( len(X_sar)   )
    if ff_gps   !='None': synth_gps = np.zeros((len(X_gps),len(data_gps[0])))
    if ff_lev   !='None': synth_lev = np.zeros( len(X_lev)   )
    if ff_edm   !='None': synth_edm = np.zeros( len(X_edm)   )
    if ff_tlt   !='None': synth_tlt = np.zeros((len(X_tlt),2))
    if ff_srn   !='None': synth_srn = np.zeros( len(X_srn)   )
    
    nd = 0
    ndtrue = 0
    
    for i_sorg in range(len(mysources)):
# set up the parameters for forward functions call
        type_sorg = mysources[i_sorg]['index']
        
        paramsall = np.zeros(mysources[i_sorg]['param_n'])
        
        for iparam in range(mysources[i_sorg]['param_n']):
            if(parflag[nd+iparam]):
                paramsall[iparam] = params[ndtrue]
                ndtrue+=1
            else:
                paramsall[iparam] = bounds[nd+iparam][0]
        
        unknowns = dict(zip(mysources[i_sorg]['param_l'],paramsall))
        #print(unknowns,'\n')
        
        nd += mysources[i_sorg]['param_n']
        unknowns['nu'] = ni

        if(type_sorg == 5):
            unknowns['opt'] = okada_mode[i_sorg]

# separate calls for each dataset type        
        
        if ff_sar[0]!='None':
            if(type_sorg == 0):
                ux,uy,uz = forward.mogi(   X_sar, Y_sar, **unknowns)
            if(type_sorg == 1):
                ux,uy,uz = forward.mctigue(X_sar, Y_sar, **unknowns)
            if(type_sorg == 2):
                ux,uy,uz = forward.fialko( X_sar, Y_sar, **unknowns)
            if(type_sorg == 3):
                ux,uy,uz = forward.yang(   X_sar, Y_sar, **unknowns)
            if(type_sorg == 4):
                ux,uy,uz = forward.davis(  X_sar, Y_sar, **unknowns)
            if(type_sorg == 5):
                ux,uy,uz = forward.okada(  X_sar, Y_sar, **unknowns)
               
            utot = np.array([ux,uy,uz])
            utot = np.transpose(utot)
            ulos = np.sum(utot*los_sar,axis=1)
            synth_sar += ulos

        if ff_gps!='None':
            if(type_sorg == 0):
                ux,uy,uz = forward.mogi(   X_gps, Y_gps, **unknowns)
            if(type_sorg == 1):
                ux,uy,uz = forward.mctigue(X_gps, Y_gps, **unknowns)
            if(type_sorg == 2):
                ux,uy,uz = forward.fialko( X_gps, Y_gps, **unknowns)
            if(type_sorg == 3):
                ux,uy,uz = forward.yang(   X_gps, Y_gps, **unknowns)
            if(type_sorg == 4):
                ux,uy,uz = forward.davis(  X_gps, Y_gps, **unknowns)
            if(type_sorg == 5):
                ux,uy,uz = forward.okada(  X_gps, Y_gps, **unknowns)
                
            synth_gps[:,0] += ux
            synth_gps[:,1] += uy
            if(len(data_gps[0]) == 3):synth_gps[:,2] += uz
                      
        if ff_lev!='None':
            if(type_sorg == 0):
                ux,uy,uz = forward.mogi(   X_lev, Y_lev, **unknowns)
            if(type_sorg == 1):
                ux,uy,uz = forward.mctigue(X_lev, Y_lev, **unknowns)
            if(type_sorg == 2):
                ux,uy,uz = forward.fialko( X_lev, Y_lev, **unknowns)
            if(type_sorg == 3):
                ux,uy,uz = forward.yang(   X_lev, Y_lev, **unknowns)
            if(type_sorg == 4):
                ux,uy,uz = forward.davis(  X_lev, Y_lev, **unknowns)
            if(type_sorg == 5):
                ux,uy,uz = forward.okada(  X_lev, Y_lev, **unknowns)
            
            synth_lev += uz

        if ff_edm!='None':
            X_edm0 = X_edm[:,0]
            Y_edm0 = Y_edm[:,0]
            X_edm1 = X_edm[:,1]
            Y_edm1 = Y_edm[:,1]
            if(type_sorg == 0):
                ux0,uy0,uz0 = forward.mogi(   X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.mogi(   X_edm1, Y_edm1, **unknowns)
            if(type_sorg == 1):
                ux0,uy0,uz0 = forward.mctigue(X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.mctigue(X_edm1, Y_edm1, **unknowns)
            if(type_sorg == 2):
                ux0,uy0,uz0 = forward.fialko( X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.fialko( X_edm1, Y_edm1, **unknowns)
            if(type_sorg == 3):
                ux0,uy0,uz0 = forward.yang(   X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.yang(   X_edm1, Y_edm1, **unknowns)
            if(type_sorg == 4):
                ux0,uy0,uz0 = forward.davis(  X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.davis(  X_edm1, Y_edm1, **unknowns)
            if(type_sorg == 5):
                ux0,uy0,uz0 = forward.okada(  X_edm0, Y_edm0, **unknowns)
                ux1,uy1,uz1 = forward.okada(  X_edm1, Y_edm1, **unknowns)
                
            ddxx  = X_edm0 - X_edm1
            ddyy  = Y_edm0 - Y_edm1
            dist1 = np.sqrt(ddxx**2 + ddyy**2)
            ddxx  += ux0 - ux1
            ddyy  += uy0 - uy1
            dist2 = np.sqrt(ddxx**2 + ddyy**2)
            synth_edm += (dist2 - dist1)

        if ff_tlt!='None':
            delta = 2.
            if(type_sorg == 0):
                uxpX,uypX,uzpX = forward.mogi(   X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.mogi(   X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.mogi(   X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.mogi(   X_tlt, Y_tlt-delta, **unknowns)
            if(type_sorg == 1):
                uxpX,uypX,uzpX = forward.mctigue(X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.mctigue(X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.mctigue(X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.mctigue(X_tlt, Y_tlt-delta, **unknowns)
            if(type_sorg == 2):
                uxpX,uypX,uzpX = forward.fialko( X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.fialko( X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.fialko( X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.fialko( X_tlt, Y_tlt-delta, **unknowns)
            if(type_sorg == 3):
                uxpX,uypX,uzpX = forward.yang(   X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.yang(   X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.yang(   X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.yang(   X_tlt, Y_tlt-delta, **unknowns)
            if(type_sorg == 4):
                uxpX,uypX,uzpX = forward.davis(  X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.davis(  X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.davis(  X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.davis(  X_tlt, Y_tlt-delta, **unknowns)
            if(type_sorg == 5):
                uxpX,uypX,uzpX = forward.okada(  X_tlt+delta, Y_tlt, **unknowns)
                uxmX,uymX,uzmX = forward.okada(  X_tlt-delta, Y_tlt, **unknowns)
                uxpY,uypY,uzpY = forward.okada(  X_tlt, Y_tlt+delta, **unknowns)
                uxmY,uymY,uzmY = forward.okada(  X_tlt, Y_tlt-delta, **unknowns)

            synth_tlt[:,0] += (uzpX-uzmX)*1.e6/delta/2.
            synth_tlt[:,1] += (uzpY-uzmY)*1.e6/delta/2.

        if ff_srn!='None':
            delta = 2.
            fact = (1.-2.*ni)/(1.+ni)
            if(type_sorg == 0):
                uxpX,uypX,uzpX = forward.mogi(   X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.mogi(   X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.mogi(   X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.mogi(   X_srn, Y_srn-delta, **unknowns)
            if(type_sorg == 1):
                uxpX,uypX,uzpX = forward.mctigue(X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.mctigue(X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.mctigue(X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.mctigue(X_srn, Y_srn-delta, **unknowns)
            if(type_sorg == 2):
                uxpX,uypX,uzpX = forward.fialko( X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.fialko( X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.fialko( X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.fialko( X_srn, Y_srn-delta, **unknowns)
            if(type_sorg == 3):
                uxpX,uypX,uzpX = forward.yang(   X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.yang(   X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.yang(   X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.yang(   X_srn, Y_srn-delta, **unknowns)
            if(type_sorg == 4):
                uxpX,uypX,uzpX = forward.davis(  X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.davis(  X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.davis(  X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.davis(  X_srn, Y_srn-delta, **unknowns)
            if(type_sorg == 5):
                uxpX,uypX,uzpX = forward.okada(  X_srn+delta, Y_srn, **unknowns)
                uxmX,uymX,uzmX = forward.okada(  X_srn-delta, Y_srn, **unknowns)
                uxpY,uypY,uzpY = forward.okada(  X_srn, Y_srn+delta, **unknowns)
                uxmY,uymY,uzmY = forward.okada(  X_srn, Y_srn-delta, **unknowns)

            synth_srn += fact*(uxpX - uxmX + uypY - uymY)*1.e6/delta/2.
                
    return

# -----------------------------------------------------------------------------
# NEIGHBOURHOOD ALGORITHM

def chi_square(dd,tt,ee):
    chi2 = np.sum(((dd-tt)/ee)**2)
    chi2 /= dd.size
    return chi2

def na_obj(params):
    func = None
    
    wchi2_sar = 0.
    wchi2_gps = 0.
    wchi2_lev = 0.
    wchi2_edm = 0.
    wchi2_tlt = 0.
    wchi2_srn = 0.
    
    synth(params)
             
    if ff_sar[0]!='None':
        chi2_sar = chi_square(data_sar,synth_sar,err_sar)
        wchi2_sar = w_sar*chi2_sar
    if ff_gps!='None':   
        chi2_gps = chi_square(data_gps,synth_gps,err_gps)
        wchi2_gps = w_gps*chi2_gps
    if ff_lev!='None':   
        chi2_lev = chi_square(data_lev,synth_lev,err_lev)
        wchi2_lev = w_lev*chi2_lev
    if ff_edm!='None':   
        chi2_edm = chi_square(data_edm,synth_edm,err_edm)
        wchi2_edm = w_edm*chi2_edm
    if ff_tlt!='None':   
        chi2_tlt = chi_square(data_tlt,synth_tlt,err_tlt)
        wchi2_tlt = w_tlt*chi2_tlt
    if ff_srn!='None':   
        chi2_srn = chi_square(data_srn,synth_srn,err_srn)
        wchi2_srn = w_srn*chi2_srn
        
    func = wchi2_sar + wchi2_gps + wchi2_lev + wchi2_edm + wchi2_tlt + wchi2_srn
    
    return func

def my_nei_alg(samp1,samp2,samp3):
    print('\nNEIGHBOURHOOD ALGORITM running...')
    num_samp   = samp1
    num_resamp = samp2
    num_iter   = samp3
    
    ndim = len(bounds_true)
    
    srch_NA = NAsearch.Searcher(
        objective   = na_obj,
        limits      = bounds_true,
        num_samp    = num_samp,
        num_resamp  = num_resamp,
        names       = labels_true,
        maximize    = False,
        verbose     = True
        )

    srch_NA.update(num_iter)
    flat_samples = srch_NA.sample_dataframe
    flat_samples = flat_samples.to_numpy()
    
    best = flat_samples[0,2:]
    print('\nBEST PARAMETERS\n',best)
    
### Write results of NA    
    write_results(flat_samples[:,2:],
                  truths = best,
                  extra   = flat_samples[:,:2])
    
    if(plotyn == True):

### Plot parameters sampling
        if(ndim >= 1):
            plot_params(flat_samples,
                    labels   = labels_true,
                    filename = os.path.join(fold_inout,'VSM_params.png'))

### Plot 1D 2D Density Distributions
        if(ndim >= 2):
            plot_1D_2D(flat_samples[:,2:],
                   truths   = best,
                   labels   = labels_true,
                   filename = os.path.join(fold_inout,'VSM_1D2D.png'), 
                   skip     = nskip)

    return flat_samples

# -----------------------------------------------------------------------------
# BAYESIAN INFERENCE

def log_likelihood(dd,tt,ee):
    chi2 = chi_square(dd,tt,ee)
    ee2 = ee**2
    log_lik = -0.5 * (dd.size* chi2 + np.sum(np.log(ee2*2.*np.pi)) )
    
    return log_lik
 
def log_likelitot(params):
    
    log_lik_sar = 0.
    log_lik_gps = 0.
    log_lik_lev = 0.
    log_lik_edm = 0.
    log_lik_tlt = 0.
    log_lik_srn = 0.
    
    synth(params)
    
    if ff_sar[0]!='None':   
        log_lik_sar = log_likelihood(data_sar,synth_sar,err_sar)
    if ff_gps!='None': 
        log_lik_gps = log_likelihood(data_gps,synth_gps,err_gps)
    if ff_lev!='None':   
        log_lik_lev = log_likelihood(data_lev,synth_lev,err_lev)
    if ff_edm!='None':   
        log_lik_edm = log_likelihood(data_edm,synth_edm,err_edm)
    if ff_tlt!='None':   
        log_lik_tlt = log_likelihood(data_tlt,synth_tlt,err_tlt)
    if ff_srn!='None':   
        log_lik_srn = log_likelihood(data_srn,synth_srn,err_srn)
        
    log_lik_tot = log_lik_sar*w_sar + log_lik_gps*w_gps + log_lik_lev*w_lev + \
                  log_lik_edm*w_edm + log_lik_tlt*w_tlt + log_lik_srn*w_srn
                  
    return log_lik_tot

def log_prior(params):
    k = 0
    for i in range(len(bounds_true)):
        if bounds_true[i][0] <= params[i] <= bounds_true[i][1]:
            k+=1
    if(k != len(bounds_true)):
        ret = -np.inf
    else:
        ret = 0
    
    return ret

def log_probability(params):
    lp = log_prior(params)
    if not np.isfinite(lp):
        return -np.inf
    return lp + log_likelitot(params)

def my_bay_alg(samp1,samp2,samp3,excl=80,nbins=40):
    
    nwalkers = samp1
    thin     = samp2
    nsteps   = samp3
    
    print('\nBAYESIAN INFERENCE running...')
    ndim = len(bounds_true)
    
    pos0 = np.random.random((nwalkers, ndim))
    pos = np.zeros((nwalkers,ndim))
    for i in range(ndim):
        pos[:,i] = pos0[:,i]*(bounds_true[i][1]-bounds_true[i][0])+bounds_true[i][0]
    
    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_probability)
  
    sampler.run_mcmc(pos,nsteps,progress=True)

    flat_samples = sampler.get_chain(discard=excl, thin=thin, flat=True)

    mean  = np.zeros(ndim)
    sigma = np.zeros(ndim)
    print('\nMEAN PARAMETERS and associated STANDARD DEVIATION')
    for i in range(ndim):
        mcmc = np.percentile(flat_samples[:, i], [16, 50, 84])
        mean[i] = mcmc[1]
        q = np.diff(mcmc)
        sigma[i] = np.sum(q)/2.
        print(labels_true[i],mean[i],'+-',sigma[i])

# -----------------------------------------------------------------------------
# RESULTS - PLOT
# -----------------------------------------------------------------------------

### Write results of BO 
    write_results(flat_samples,
                  truths = mean,
                  sigma   = sigma)

    if(plotyn == True):
        
### Plot parameters sampling
        if(ndim >= 1):
            plot_params(flat_samples,
                    labels   = labels_true,
                    filename = os.path.join(fold_inout,'VSM_params.png'))
        
### Plot 1D 2D Posterior Probability Density Distribution    
        if(ndim >= 2):
            plot_1D_2D(flat_samples,
                   truths   = mean,
                   labels   = labels_true,
                   filename = os.path.join(fold_inout,'VSM_1D2D.png'), 
                   skip     = int(nskip/thin))

    return flat_samples

# -----------------------------------------------------------------------------
# RESULTS - WRITE RESULTS AND METADATA
# -----------------------------------------------------------------------------

# WRITE METADATA FOR EVENT, EACH DATASET, and EACH SOURCE
def write_event_metadata(misfit):
    print("\nWriting event metadata of\n",inversion_id)
    metadataout = {
        "inversion_id": inversion_id,
        "inversion_provider": "INGV",
        "product_license": "https://github.com/EliTras/VSM/blob/main/VSM/license.lic",
        "product_format": "Shapefile & GeoJSON",
        "product_doi": None,
        "catalog_doi": None,
        "file_modification_time": datetime.datetime.utcnow().isoformat() + "Z",
        "production_level": "reviewed",
        "inversion_reference": "https://doi.org/10.3389/feart.2022.917222",
        "inversion_software": "VSM (INGV modeling software)",
        "event_type": "volcanic unrest",
        "event_keywords": "insar, volcano, modeling, inversion, unrest",
        "event_name": zone,
        "zone": zone,
        "observation_time_start": inversion_id[9:17],
        "observation_time_end":  inversion_id[18:26],
        "number_of_sources": n_sources,
        "source_list": inverted_sources,     
        "elastic_properties": [
            {
            "shear modulus": mu,
            "Poisson coefficient": ni
            }
        ],
        "number_of_datasets": len(inverted_dataset),
        "inverted_datasets": inverted_dataset,
        "misfit": round(misfit,4),
        "additional_remarks": None,
        "metadata_version": "1.0"
    }      
    with open(os.path.join(fold_inout,inversion_id+'_metadata.json'), "w") as ff:
        json.dump(metadataout, ff, indent=2)
        
def write_data_metadata(filename_temp,basein,base,n_data):
    try:
        global zone
        with open(basein+'_metadata.json', "r") as f:
            metadatain = json.load(f)
            #print('\n\n',metadatain.keys())  # root keys
            
            #variables = metadatain.get("variables", [])
            #for var in variables:
            #    print(f"- {var['name']}: {var.get('unit')} ({var.get('description')})")
    
        print("\nWriting metadata for datafile\n",filename_temp)
        zone = metadatain.get("zone")
        metadataout = {
            "inversion_id": inversion_id,
            "displacement_data_origin": metadatain.get("displacement_data_origin"),
            "file_name":    base+'_model.shp',
            "product_format": "Shapefile",
            "feature_type": "Point",
            "file_modification_time": datetime.datetime.utcnow().isoformat() + "Z",
            "number_of_features": n_data,
            "coordinate_system": metadatain.get("coordinate_system"),
            "bounding_box": metadatain.get("bounding_box"),
            "zone": zone,
            "value_unit": metadatain.get("value_unit"),
            "measurement_type": metadatain.get("measurement_type"),
            "sensor": metadatain.get("sensor"),
            "orbit_direction": metadatain.get("orbit_direction"),
            "incidence_angle": metadatain.get("incidence_angle"),
            "heading_angle": metadatain.get("heading_angle"),
            "date_of_measurement_start": metadatain.get("date_of_measurement_start"),
            "date_of_measurement_end": metadatain.get("date_of_measurement_end"),
            "description": metadatain.get("description"),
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
                    "unit": "m or m/yr",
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
                },
                {
                    "name": "Modeled",
                    "value_unit": "m o m/yr",
                    "description": "Predicted displacement according to the model"
                },
                {
                    "name": "Residuals",
                    "value_unit": "m o m/yr",
                    "description": "Difference between observed and modeled data"
                }
            ]
        }      
        with open(os.path.join(fold_inout,base+'_model_metadata.json'), "w") as ff:
            json.dump(metadataout, ff, indent=2)      
    except:
        print("\nNo metadata associated with input dataset",basein, 
              'so no metadata for ',filename_temp)
def round_floats(obj, precision=4):
    """
    Rounds floats in dict, list, tuple
    """
    if isinstance(obj, float):
        return round(obj, precision)
    elif isinstance(obj, dict):
        return {k: round_floats(v, precision) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [round_floats(elem, precision) for elem in obj]
    elif isinstance(obj, tuple):
        return tuple(round_floats(elem, precision) for elem in obj)
    else:
        return obj

def source_feature_collection_com(source,attributes,geometry,properties):
    features = []
    feature = geojson.Feature(geometry=geometry, properties=properties)
    features.append(feature)

    feature_collection = geojson.FeatureCollection(features)
    # === GEOJSON ROOT ===
    feature_collection = OrderedDict()
    feature_collection["type"] = "FeatureCollection"
    feature_collection["inversion_id"] = inversion_id
    feature_collection["model_time_start"] = inversion_id[9:17]
    feature_collection["model_time_end"] = inversion_id[18:26]  
    feature_collection["production_level"] = "reviewed"
    feature_collection["product_format"] = "GeoJSON"
    feature_collection["file_modification_time"] = datetime.datetime.utcnow().isoformat() + "Z"
    feature_collection['model_source'] = source['name']
    feature_collection['model_reference'] = source['model_reference']
    feature_collection['elastic_properties'] = [
        {
            "shear modulus": mu,
            "Poisson coefficient": ni
        }        
    ]
    feature_collection["number_of_datasets"] = len(inverted_dataset)
    feature_collection["inverted_datasets"] = inverted_dataset
    feature_collection["number_of_sources"] = n_sources
    feature_collection["crs_info"] = "EPSG:4326 (WGS84)"
    # === GEOJSON ATTRIBUTES ===
    feature_collection["attributes"] = attributes
    # === GEOJSON FEATURES ===
    feature_collection["features"] = features
    return feature_collection

    
# WRITE RESULTS
def write_results(samples, truths, sigma=None, extra=None):
    
    ndim = len(truths)

    nbins = 40
    
### Reconstruct best fit model with synthetic data associated
    chi2_final = na_obj(truths)
    print('\nTotal misfit of the optimal model {:10.4f}'.format(chi2_final))

## Save sources in a GEO-JSON metadata file
    nd = 0
    ndtrue = 0
    for i_sorg in range(len(mysources)):
        
        source = mysources[i_sorg]
        paramsall = np.zeros(source['param_n'])
        for iparam in range(source['param_n']):
            if(parflag[nd+iparam]):
                paramsall[iparam] = truths[ndtrue]
                ndtrue+=1
            else:
                paramsall[iparam] = bounds[nd+iparam][0]
        nd += source['param_n']
        print('\nFull list of optimal parameters for source #',i_sorg+1)
        print(source['name'],'\n',paramsall)
        labels = source['param_l']
        if(source['index']!= 5):
            x = paramsall[labels.index('CoordE')]
            y = paramsall[labels.index('CoordN')]
        else:
            x = paramsall[labels.index('xtlc')]
            y = paramsall[labels.index('ytlc')]
        
        lon, lat = utm_to_lonlat(x, y, crs_utm)
        
        if(source['index']!= 5):
            paramsall[labels.index('CoordE')] = lon
            paramsall[labels.index('CoordN')] = lat
            geometry = geojson.Point((lon, lat))
            
        else:
            TLC    = [paramsall[labels.index('xtlc')],
                      paramsall[labels.index('ytlc')],
                      paramsall[labels.index('Top_d_m')]] 
            l      =  paramsall[labels.index('Length_m')]
            w      =  paramsall[labels.index('Width_m')]
            strike =  paramsall[labels.index('Strike_d')]
            dip    =  paramsall[labels.index('Dip_d')]
            vertices,trace = utilities.fault_vertices(TLC,l,w,strike,dip)
            paramsall[labels.index('xtlc')] = lon
            paramsall[labels.index('ytlc')] = lat
            lons, lats = utm_to_lonlat(vertices[:,0], vertices[:,1], crs_utm)
            
            ring = [
                [lons[0], lats[0], -vertices[0,2]],
                [lons[1], lats[1], -vertices[1,2]],
                [lons[2], lats[2], -vertices[2,2]],
                [lons[3], lats[3], -vertices[3,2]],
                [lons[0], lats[0], -vertices[0,2]],
            ]
            geometry = geojson.Polygon([ring])
            
        properties = {}
        for j, label in enumerate(labels):
            properties[label] = paramsall[j]

        if(len(mysources) == 1):
            ext = ''
        else:
            ext = str(i_sorg+1)
            
# MOGI SOURCE      
        if(source['index']== 0):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_sphere_ps.geojson')

            # estimated parameters
            properties['Radius_m'] = paramsall[labels.index('Depth_m')]/4
    
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source center"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source center"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source center"},
                {"name": labels[3], "value_unit": "m^3 or m^3/yr",
                 "description": "Volume variation or volume variation rate"},
                {"name": "Radius_m", "value_unit": "m",
                 "description": "Estimated radius considering 1/4 of the depth"},
            ]

            # create 3D ellipsoid
            filename_temp_3D = os.path.join(fold_inout, 'source'+ext+'_sphere_ps_3D.geojson')
            x_3d, y_3d = latlon_to_utm33(properties['CoordN'], properties['CoordE'])
            center_3d = (x_3d, y_3d, -properties['Depth_m'])
            radius_z_3d = properties['Depth_m'] / 4
            radius_m_3d = properties['Radius_m']
            points_3d, triangles = generate_ellipsoid_cubed_sphere(
                radius_m_3d, radius_m_3d, radius_z_3d, resolution=10, center=center_3d
            )
            export_geojson_3d_latlon(points_3d, triangles, filename_temp_3D)
            
# MCTIGUE SOURCE      
        if(source['index']== 1):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_sphere_fv.geojson')

            # estimated parameters
            dpmu = paramsall[labels.index('DP_mu')]
            r = paramsall[labels.index('Radius_m')]
            d = paramsall[labels.index('Depth_m')]
            DV_m3 = utilities.volume_var_mctigue(dpmu,r,d)
            properties['DV_m3'] = DV_m3
    
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source center"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source center"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source center"},
                {"name": labels[3], "value_unit": "m",
                 "description": "Radius of the spherical source"},
                {"name": labels[4], "value_unit": "",
                 "description": "Ratio between the overpressure and the shear modulus"},
                {"name": "DV_m3", "value_unit": "m^3 or m^3/yr",
                 "description": "Estimated volume variation or volume variation rate"},
            ]

            # create 3D sphere
            filename_temp_3D = os.path.join(fold_inout,'source'+ext+'_sphere_fv_3D.geojson')
            x_3d, y_3d = latlon_to_utm33(properties['CoordN'], properties['CoordE'])
            center_3d = (x_3d, y_3d, -properties['Depth_m'])
            radius_m_3d = properties['Radius_m']
            points_3d, triangles = generate_ellipsoid_cubed_sphere(
                radius_m_3d, radius_m_3d, radius_m_3d, resolution=10, center=center_3d
            )
            export_geojson_3d_latlon(points_3d, triangles, filename_temp_3D)

# PENNY-SHAPED CRACK SOURCE      
        if(source['index']== 2):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_penny_sc.geojson')

            # estimated parameters
            dpmu  = paramsall[labels.index('DP_mu')]
            r     = paramsall[labels.index('Radius_m')]
            DV_m3 = utilities.volume_var_penny(dpmu,r,ni)
            properties['DV_m3'] = DV_m3
    
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source center"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source center"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source center"},
                {"name": labels[3], "value_unit": "m",
                 "description": "Radius of the penny-shaped crack source"},
                {"name": labels[4], "value_unit": "",
                 "description": "Ratio between the overpressure and the shear modulus"},
                {"name": "DV_m3", "value_unit": "m^3 or m^3/yr",
                 "description": "Estimated volume variation or volume variation rate"},
            ]

            # create 3D ellipsoid
            filename_temp_3D = os.path.join(fold_inout,'source'+ext+ '_penny_sc_3D.geojson')
            x_3d, y_3d = latlon_to_utm33(properties['CoordN'], properties['CoordE'])
            center_3d = (x_3d, y_3d, -properties['Depth_m'])
            radius_z_3d = properties['Radius_m'] / 1000
            radius_m_3d = properties['Radius_m']
            points_3d, triangles = generate_ellipsoid_cubed_sphere(
                radius_m_3d, radius_m_3d, radius_z_3d, resolution=10, center=center_3d
            )
            export_geojson_3d_latlon(points_3d, triangles, filename_temp_3D)

# SPHEROID SOURCE      
        if(source['index']== 3):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_spheroid.geojson')

            # estimated parameters
            dpmu       = paramsall[labels.index('DP_mu')]
            s_axis_max = paramsall[labels.index('S_axis_max')]
            ratio      = paramsall[labels.index('Ratio')]
            DV_m3 = utilities.volume_var_yang(dpmu,s_axis_max,ratio)
            properties['DV_m3'] = DV_m3
    
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source center"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source center"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source center"},
                {"name": labels[3], "value_unit": "m",
                 "description": "Semi-major axis of the spheroidal source"},
                {"name": labels[4], "value_unit": "",
                 "description": "Ratio between semi-minor and semi-major axes"},
                {"name": labels[5], "value_unit": "",
                 "description": "Ratio between the overpressure and the shear modulus"},
                {"name": labels[6], "value_unit": "decimal deg",
                 "description": "Strike angle (positive counter-clock wise from East)"},
                {"name": labels[7], "value_unit": "decimal deg",
                 "description": "Dip angle (0 = horizontal, 90 = vertical)"},
                {"name": "DV_m3", "value_unit": "m^3 or m^3/yr",
                 "description": "Estimated volume variation or volume variation rate"},
            ]

            # 3D spheroid (prolate: a, b, b)
            filename_temp_3D = os.path.join(fold_inout, 'source'+ext+'_spheroid_3D.geojson')
            # Convert center from lat/lon to UTM33
            x_3d, y_3d = latlon_to_utm33(properties['CoordN'], properties['CoordE'])
            center_3d = (x_3d, y_3d, -properties['Depth_m'])
            a_axis = properties['S_axis_max']
            b_axis = properties['S_axis_max'] * properties['Ratio']

            # Generate ellipsoid centered at origin
            points_3d, triangles = generate_ellipsoid_cubed_sphere(
                a_axis, b_axis, b_axis, resolution=10, center=(0, 0, 0)
            )
            # Rotate according to strike and dip
            points_3d_rot = rotate_points(points_3d, properties['Strike_d'], properties['Dip_d'])
            # Translate to the correct UTM center and depth
            points_3d_rot[:, 0] += center_3d[0]
            points_3d_rot[:, 1] += center_3d[1]
            points_3d_rot[:, 2] += center_3d[2]
            # Export as GeoJSON
            export_geojson_3d_latlon(points_3d_rot, triangles, filename_temp_3D)

# MOMENT-TENSOR SOURCE      
        if(source['index']== 4):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_moment_tensor.geojson')

            # estimated parameters
    
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source center"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source center"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source center"},
                {"name": labels[3], "value_unit": "Pa",
                 "description": "P_11 of the moment tensor source"},
                {"name": labels[4], "value_unit": "Pa",
                 "description": "P_22 of the moment tensor source"},
                {"name": labels[5], "value_unit": "Pa",
                 "description": "P_33 of the moment tensor source"},
                {"name": labels[6], "value_unit": "Pa",
                 "description": "P_12 of the moment tensor source"},
                {"name": labels[7], "value_unit": "Pa",
                 "description": "P_23 of the moment tensor source"},
                {"name": labels[8], "value_unit": "Pa",
                 "description": "P_31 of the moment tensor source"},
            ]

# RECTANGULAR DISLOCATION SOURCE      
        if(source['index']== 5):
            filename_temp = os.path.join(fold_inout,'source'+ext+'_dislocation.geojson')

            # estimated parameters
            
            attributes = [
                {"name": labels[0], "value_unit": "decimal deg",
                 "description": "Longitude of the source top left corner"},
                {"name": labels[1], "value_unit": "decimal deg",
                 "description": "Latitude of the source top left corner"},
                {"name": labels[2], "value_unit": "m",
                 "description": "Depth of the source top edge (positive downwards)"},
                {"name": labels[3], "value_unit": "m",
                 "description": "Length of the source"},
                {"name": labels[4], "value_unit": "m",
                 "description": "Width of the source"},
                {"name": labels[5], "value_unit": "decimal deg",
                 "description": "Strike angle (North-South dipping East --> strike = 0, then clockwise"},
                {"name": labels[6], "value_unit": "decimal deg",
                 "description": "Dip angle (0 horizontal, 90 vertical)"},
                {"name": labels[7], "value_unit": "m or m/yr (S mode) or decimal deg (R mode)",
                 "description": "Strike-slip (S-mode) or Rake angle (R mode: 0 left-lateral, 90 inverse, -90 normal, +-180 right lateral)"},
                {"name": labels[8], "value_unit": "m or m/yr",
                 "description": "Dip-slip (S mode) or slip (R mode)"},
                {"name": labels[9], "value_unit": "m or m/yr",
                 "description": "Opening or opening rate"},
            ]

        feature_collection = source_feature_collection_com(source,
                                                           attributes,
                                                           geometry,
                                                           properties)

        rounded_feature_collection = round_floats(feature_collection)
        with open(filename_temp, "w") as f:
            geojson.dump(rounded_feature_collection, f, indent=2)
        inverted_sources.append(os.path.splitext(os.path.basename(filename_temp))[0])

### Save synthetic data with metadata (possibly)
    if ff_sar[0] != 'None':
        n_index = 0
        for i in range(len(n_sar)):
            basein, ext = os.path.splitext(ff_sar[i])
            base = os.path.splitext(os.path.basename(ff_sar[i]))[0]
            #ext = ff_sar[i][-3:]
            if(ext == '.shp'):
                filename_temp = os.path.join(fold_inout,base+'_model.shp')
                
                w = shapefile.Writer(filename_temp)
                w.field("East",      "F", decimal=5)
                w.field("North",     "F", decimal=5)
                w.field("Observed",  "F", decimal=5)
                w.field("Sigma",     "F", decimal=5)
                w.field("Coef_east", "F", decimal=3)
                w.field("Coef_north","F", decimal=3)
                w.field("Coef_up",   "F", decimal=3)
                w.field("Modeled",   "F", decimal=5)
                w.field("Residuals", "F", decimal=5)
                       
                for k in range(n_index,n_sar[i]+n_index):
                    lon, lat = utm_to_lonlat(X_sar[k],Y_sar[k],crs_utm)
                    w.point(lon,lat)
                    w.record(lon,lat,
                             data_sar[k],err_sar[k],
                             los_sar[k,0],los_sar[k,1],
                             los_sar[k,2],synth_sar[k],
                             data_sar[k]-synth_sar[k])
                w.close()
                prj_file = filename_temp.replace('.shp', '.prj')
                with open(prj_file, "w") as fprj:
                    fprj.write(crs_lonlat.to_wkt(version="WKT1_GDAL"))
                n_index += n_sar[i]
                write_data_metadata(filename_temp,basein,base,n_sar[i])
            else:
                if len(n_sar) == 1:
                    filename_temp = os.path.join(fold_inout,'VSM_synth_sar.csv')
                    all_sar = np.asarray([X_sar,Y_sar,data_sar,synth_sar,data_sar-synth_sar])
                else:
                    filename_temp = os.path.join(fold_inout,'VSM_synth_sar'+str(i+1)+'.csv')
                    xx = X_sar[n_index:n_sar[i]+n_index]
                    yy = Y_sar[n_index:n_sar[i]+n_index]
                    dd = data_sar[n_index:n_sar[i]+n_index]
                    ss = synth_sar[n_index:n_sar[i]+n_index]
                    n_index += n_sar[i]
                    all_sar = np.asarray([xx,yy,dd,ss,dd-ss])
                    hd='coo_X,coo_Y,data_sar,synth_sar,resid_sar'
                form  = 2*'%.2f,'+3*'%.5e,'
                form= form[:-1]
                np.savetxt(filename_temp,all_sar.transpose(),delimiter=',',header=hd,comments='',fmt=form)   

    if ff_gps != 'None':
        filename_temp = os.path.join(fold_inout,'VSM_synth_gps.csv')
        if(len(data_gps[0])==3):
               all_gps = np.asarray([X_gps,Y_gps,synth_gps[:,0],synth_gps[:,1],synth_gps[:,2],
                                           data_gps[:,0], data_gps[:,1], data_gps[:,2],
                                           err_gps[:,0],  err_gps[:,1],  err_gps[:,2]])
               hd='coo_X,coo_Y,synth_gps_E,synth_gps_N,synth_gps_Z,data_gps_E,data_gps_N,data_gps_Z,err_gps_E,err_gps_N,err_gps_Z'
               form  = 2*'%.2f,'+9*'%.5e,'
        else:
               all_gps = np.asarray([X_gps,Y_gps,synth_gps[:,0],synth_gps[:,1],
                                           data_gps[:,0], data_gps[:,1],
                                            err_gps[:,0],  err_gps[:,1]])
               hd='coo_X,coo_Y,synth_gps_E,synth_gps_N,data_gps_E,data_gps_N,err_gps_E,err_gps_N'
               form  = 2*'%.2f,'+6*'%.5e,'
        form= form[:-1]
        np.savetxt(filename_temp,all_gps.transpose(),delimiter=',',header=hd,comments='',fmt=form)
    if ff_lev != 'None':
        filename_temp = os.path.join(fold_inout,'VSM_synth_lev.csv')
        all_lev = np.asarray([X_lev,Y_lev,synth_lev,data_lev,err_lev])
        hd='coo_X,coo_Y,synth_lev,data_lev,err_lev'
        form  = 2*'%.2f,'+3*'%.5e,'
        form= form[:-1]
        np.savetxt(filename_temp,all_lev.transpose(),delimiter=',',header=hd,comments='',fmt=form)
    if ff_edm != 'None':
        filename_temp = os.path.join(fold_inout,'VSM_synth_edm.csv')
        all_edm = np.asarray([X_edm[:,0],Y_edm[:,0],X_edm[:,1],Y_edm[:,1],synth_edm,data_edm,err_edm])
        hd='coo_X0,coo_Y0,coo_X1,coo_Y1,synth_sar,data_sar,err_sar'
        form  = 4*'%.2f,'+3*'%.5e,'
        form= form[:-1]
        np.savetxt(filename_temp,all_edm.transpose(),delimiter=',',header=hd,comments='',fmt=form)
    if ff_tlt != 'None':
        filename_temp = os.path.join(fold_inout,'VSM_synth_tlt.csv')
        all_tlt = np.asarray([X_tlt,Y_tlt,synth_tlt[:,0],synth_tlt[:,1],
                                           data_tlt[:,0], data_tlt[:,1],
                                            err_tlt[:,0],  err_tlt[:,1]])
        hd='coo_X,coo_Y,synth_tlt_1,synth_tlt_2,data_tlt_1,data_tlt_2,err_tlt_1,err_tlt_2'
        form  = 2*'%.2f,'+6*'%.5e,'
        form= form[:-1]
        np.savetxt(filename_temp,all_tlt.transpose(),delimiter=',',header=hd,comments='',fmt=form)   
    if ff_srn != 'None':
        filename_temp = os.path.join(fold_inout,'VSM_synth_srn.csv')
        all_srn = np.asarray([X_srn,Y_srn,synth_srn,data_srn,err_srn])
        hd='coo_X,coo_Y,synth_srn,data_srn,err_srn'
        form  = 2*'%.2f,'+3*'%.5e,'
        form= form[:-1]
        np.savetxt(filename_temp,all_srn.transpose(),delimiter=',',header=hd,comments='',fmt=form)   

### Write event metadata
    write_event_metadata(chi2_final)


### Save best fit (NA) or mean model with 1-sigma (BI)
    if(ch_opt == 0 and ndim != 0):
        filename_temp = os.path.join(fold_inout,'VSM_best.csv')
        hd=''
        for i in range(ndim):
            hd = hd+labels_true[i]+','
            best = np.array([truths])
        hd = hd[:-1]
        np.savetxt(filename_temp,best,delimiter=',',header=hd,comments='',fmt='%.7e')  
    if(ch_opt == 1 and ndim != 0):
        filename_temp = os.path.join(fold_inout,'VSM_mean.csv')
        hd = ''
        all_mean=[]
        for i in range(ndim):
            all_mean += truths[i],sigma[i]
            hd += str(labels_true[i])+','+str(labels_true[i])+'_sigma,'
        hd = hd[:-1]
        all_mean = np.array([all_mean])
        np.savetxt(filename_temp,all_mean,header=hd,comments='', fmt = (((2*ndim)-1)*('%.7e,')+'%.7e'))

### Save all models generated
    if(ch_opt == 0 and ndim != 0):
        filename_temp = os.path.join(fold_inout,'VSM_models.csv')
        dff = np.concatenate((extra,samples),axis=1)
        hd='func,iter,'+hd
        np.savetxt(filename_temp,dff,header=hd,comments='',fmt='%.6e'+',%i'+',%.7e'*ndim)
    if(ch_opt == 1 and ndim != 0):
        hd=''
        for i in range(ndim):
            hd = hd+labels_true[i]+','
            best = np.array([truths])
        hd = hd[:-1]
        filename_temp = os.path.join(fold_inout,'VSM_models.csv')
        np.savetxt(filename_temp,samples,header=hd,delimiter=',',comments='',fmt='%.7e')

### Save all models generated 1D marginal PPD 
    filename_temp = os.path.join(fold_inout,'VSM_1D.csv')
    h1d   = np.zeros((nbins,ndim))
    e1d   = np.zeros((nbins+1,ndim))
    for i in range(ndim):
        h1d[:,i], e1d[:,i] = np.histogram(samples[:,i], bins= nbins, density=True)
    
    hd = ''
    all_1D = np.zeros((nbins,ndim*2))
    for i in range(ndim):
        edge_bin = e1d[1,i] - e1d[0,i]
        edges = e1d[:-1,i] + edge_bin
        all_1D[:,i*2]= edges
        all_1D[:,i*2+1] = h1d[:,i]*edge_bin # multiply for edge bin to normalize to parameter range
        hd += str(labels_true[i])+','+str(labels_true[i])+'_1D_PPD,'
    hd = hd[:-1]
    np.savetxt(filename_temp,all_1D,header=hd,comments='', fmt = (((2*ndim)-1)*('%.5e,')+'%.5e'))

### Save all models generated 2D marginal PPD
    if(ndim >= 2):
        filename_temp = os.path.join(fold_inout,'VSM_2D.txt')
       
        with open(filename_temp, "w") as f:
            for i in range(ndim):
                for j in range(i+1,ndim):
                    h2d, e2dx,e2dy = np.histogram2d(samples[:,i],samples[:,j],bins=nbins,density=True)
                    xm = e2dx.min()
                    xp = e2dx.max()
                    ym = e2dy.min()
                    yp = e2dy.max()
                
                    hd= '2D Marginal for parameters {} and {} with ranges {:.4e} {:.4e} and {:.4e} {:.4e}'.format(labels_true[i],labels_true[j],xm,xp,ym,yp)
                    for l in range(nbins):
                        line = h2d[l]
                        line = np.array([line])
                        if(l == 0):
                            np.savetxt(f, line,header=hd, fmt='%.3e')
                        else:
                            np.savetxt(f, line, fmt='%.3e')

### Save all info from the current run of VSM
    filename_temp = os.path.join(fold_inout,'VSM.log')
    stars = '*******************************************************************************\n'
    f = open(filename_temp, "w")
    #f.writelines([l for l in open("./license.lic").readlines(2100)])
    f.write(stars)
    f.write('   VSM\n\n')
    f.write('   Volcanic and Seismic source Modelling\n\n')
    f.write('   Author: Elisa Trasatti, elisa.trasatti@ingv.it\n')
    f.write('   Istituto Nazionale di Geofisica e Vulcanologia - Rome (Italy)\n\n')
    f.write('   License: E. Trasatti, covered by GNU-GPL License\n\n')
    f.write('   Redistribution and use in source and binary forms, with or without\n')
    f.write('   modification, are permitted provided that the following conditions are met:\n')
    f.write('      * Redistributions of source code must retain the above copyright \n')
    f.write('        notice, this list of conditions and the following disclaimer.\n')
    f.write('      * Redistributions in binary form must reproduce the above copyright\n')
    f.write('        notice, this list of conditions and the following disclaimer in\n')
    f.write('        the documentation and/or other materials provided with the distribution.\n\n')
    f.write('   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" \n')
    f.write('   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE\n') 
    f.write('   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE \n')
    f.write('   ARE DISCLAIMED. IN NO EVENT SHALL THE COPY RIGHT OWNER OR CONTRIBUTORS BE\n')
    f.write('   LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR \n')
    f.write('   CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF \n')
    f.write('   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS\n')
    f.write('   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN \n')
    f.write('   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) \n')
    f.write('   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE\n')
    f.write('   POSSIBILITY OF SUCH DAMAGE.\n')
    f.write(stars)
    ##
    f.write('\n\n'+stars)
    f.write('VSM launched on '+datetime_start+'\n')
    f.write('VSM ended on    '+str(datetime.datetime.now())+'\n')
    f.write(stars+'\n')
    ##
    f.write('\n'+stars)
    f.write('  Misfits \n')
    f.write(stars)
    f.write('Dataset\tn.Data\tWeight\tMisfit_null\tMisfit\n')
    if ff_sar[0] != 'None':
        ll = len(X_sar)
        chi2_null = chi_square(data_sar,0,err_sar)
        chi2_sar  = chi_square(data_sar,synth_sar,err_sar)
        f.write('SAR\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_sar,chi2_null, chi2_sar))
    else:
        f.write('SAR\t - \t -\t    -\t\t  -\n')
    if ff_gps != 'None':
        ll = len(X_gps)
        chi2_null = chi_square(data_gps,0,err_gps)
        chi2_gps  = chi_square(data_gps,synth_gps,err_gps)
        f.write('GPS\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_gps,chi2_null, chi2_gps))
    else:
        f.write('GPS\t - \t -\t    -\t\t  -\n')
    if ff_lev != 'None':
        ll = len(X_lev)
        chi2_null = chi_square(data_lev,0,err_lev)
        chi2_lev  = chi_square(data_lev,synth_lev,err_lev)
        f.write('LEV\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_lev,chi2_null, chi2_lev))
    else:
        f.write('LEV\t - \t -\t    -\t\t  -\n')
    if ff_edm != 'None':
        ll = len(X_edm)
        chi2_null = chi_square(data_edm,0,err_edm)
        chi2_edm  = chi_square(data_edm,synth_edm,err_edm)
        f.write('EDM\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_edm,chi2_null, chi2_edm))
    else:
        f.write('EDM\t - \t -\t    -\t\t  -\n')
    if ff_tlt != 'None':
        ll = len(X_tlt)
        chi2_null = chi_square(data_tlt,0,err_tlt)
        chi2_tlt  = chi_square(data_tlt,synth_tlt,err_tlt)
        f.write('TLT\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_tlt,chi2_null, chi2_tlt))
    else:
        f.write('TLT\t - \t -\t    -\t\t  -\n')
    if ff_srn != 'None':
        ll = len(X_srn)
        chi2_null = chi_square(data_srn,0,err_srn)
        chi2_srn  = chi_square(data_srn,synth_srn,err_srn)
        f.write('SRN\t'+str(ll)+'\t%8.4f\t%8.3f\t%8.3f \n' % (w_srn,chi2_null, chi2_srn))
    else:
        f.write('SRN\t - \t -\t    -\t\t  -\n')
        
    f.write('\nTotal misfit of the preferred model '+'%8.3f' % (chi2_final))
    ##    
    f.write('\n\n'+stars)
    f.write('  Forward Models \n')
    f.write(stars)
    for i_sorg in range(len(mysources)):
        if(mysources[i_sorg]['index']!= 5):
            f.write(str(mysources[i_sorg]['name'])+'\n')
        else:
            f.write(str(mysources[i_sorg]['name'])+' with mode '+okada_mode[i_sorg]+'\n')
    ##    
    f.write('\n'+stars)
    f.write('  Unknowns \n')
    f.write(stars)
    if(ch_opt==0): f.write('Parameter\tBest\t\tRange\t\t\tStatus\n')
    if(ch_opt==1): f.write('Parameter\tMean\t\tSigma\t\tRange\t\t\tStatus\n')
       
    ndtrue = 0
    for i in range(len(labels)):
        if(len(labels[i]) < 8):
            space='\t\t'
        else:
            space='\t'
        if(parflag[i]):
            if(ch_opt == 0):
                row = labels[i]+space+'%.5e\t' % (truths[ndtrue])+str(bounds[i])+'\t true\n'
            if(ch_opt == 1):
                row = labels[i]+space+'%.5e\t%.5e\t' % (truths[ndtrue],sigma[ndtrue])+str(bounds[i])+'\t true\n'
            ndtrue+=1
        else:
            if(ch_opt == 0):
                row = labels[i]+space+'%.5e\t' % (bounds[i][0])+str(bounds[i])+' false\n'
            if(ch_opt == 1):
                row = labels[i]+space+'%.5e\t0.0\t\t' % (bounds[i][0])+str(bounds[i])+' false\n'
        f.write(row)
        
    ##    
    f.write('\n'+stars)
    f.write('  Data Inversion \n')
    f.write(stars)
    if(ch_opt==0):
        f.write('Neighbourhood Algorithm \n')
        f.write('n.Samples\tn.Resamples\tn.Iterations\n')
        f.write(str(samp1)+'\t\t'+str(samp2)+'\t\t'+str(samp3))
        f.write('\n\nTotal number of models generated '+str(samp1*samp3))
    if(ch_opt==1):
        f.write('Bayesian Inference \n')
        f.write('n.Rand.Walks\tn.Steps\n')
        f.write(str(samp1)+'\t\t'+str(samp3))
        f.write('\n\nTotal number of models generated '+str(samp1*samp3))
    ##    
    f.write('\n\n'+stars)
    f.write('  All input - VSM style \n')
    f.write(stars)
    f.write(fold_inout+'\n')
    
    try:
        if len(ff_sar)<2:
            f.write(ff_sar[0]+'\n')
        else:
            ff_sar_temp = ''
            for i in range(len(ff_sar)):
                ff_sar_temp += ff_sar[i]+' '
            f.write(ff_sar_temp+'\n')
    except:
        f.write(ff_sar[0]+'\n')
    
    f.write(ff_gps+'\n'+ff_lev+'\n'+ff_edm+'\n'+ff_tlt+'\n'+ff_srn+'\n')
    f.write(str(w_sar)+'\n'+str(w_gps)+'\n'+str(w_lev)+'\n'+str(w_edm)+'\n'+str(w_tlt)+'\n'+str(w_srn)+'\n')
    f.write(('%.2e\n' % mu)+str(ni)+'\n')
    f.write(str(len(mysources))+'\n')
    kk = 0
    for i_sorg in range(len(mysources)):
        if(mysources[i_sorg]['index']!= 5):
            f.write(str(mysources[i_sorg]['index'])+'\n')
        else:
            f.write(str(mysources[i_sorg]['index'])+' '+okada_mode[i_sorg]+'\n')
       
        for k in range(mysources[i_sorg]['param_n']):
            row = str(list(bounds[kk])[0])+'\t'+str(list(bounds[kk])[1])+'\t'+mysources[i_sorg]['param_l'][k]+'\n'
            kk +=1            
            f.write(row)
    f.write(str(ch_opt)+'\n')
    f.write(str(samp1)+' '+str(samp2)+'\n')
    f.write(str(samp3)+'\n')
    f.write(str(nskip)+'\n')
    
    f.close()
     
# -----------------------------------------------------------------------------
# PLOTS 

def plot_1D_2D(what, truths, labels,filename = None, skip = 50):

        print('\nPlotting 1D and 2D parameter marginals \n')
        
        fig2 = plt.figure(figsize=(14,14))
        if(ch_opt==0):
            corner.corner(what[:-skip],truths=list(truths),fig= fig2,labels = labels)
        if(ch_opt==1):
            corner.corner(what[skip:],truths=list(truths),fig= fig2,labels = labels)
        
        if filename:
            plt.savefig(filename)
        else:
            fig2.show()

def plot_params(what,labels,filename=None):
    
        print('\nPlotting parameters sampling')

        ndim = len(labels)
        fig3, axes = plt.subplots(ndim, figsize=(14, 14), sharex=True)
        
        if(ch_opt==0):
            samples_unsort = what[np.argsort(what[:, 1])]
            for i in range(ndim):
                if(ndim >= 2):
                    ax = axes[i]
                else:
                    ax = axes
                #print(what[:3,i])
                #print(samples_unsort[:3, i])
                ax.plot(samples_unsort[:, i+2], "k", alpha=0.3)
                ax.set_xlim(0, len(samples_unsort)-2)
                ax.set_ylabel(labels[i])
                ax.yaxis.set_label_coords(-0.1, 0.5)
            if(ndim >= 2):
                axes[-1].set_xlabel("Samples")
            else:
                axes.set_xlabel("Samples")
            
        if(ch_opt==1):
            for i in range(ndim):
                if(ndim >= 2):
                    ax = axes[i]
                else:
                    ax = axes
                ax.plot(what[:, i], "k", alpha=0.3)
                ax.set_xlim(0, len(what))
                ax.set_ylabel(labels[i])
                ax.yaxis.set_label_coords(-0.1, 0.5)
            if(ndim >= 2):
                axes[-1].set_xlabel("Samples")
            else:
                axes.set_xlabel("Samples")

        if filename:
            plt.savefig(filename)
        else:
            fig3.show()

# -----------------------------------------------------------------------------

                
# -----------------------------------------------------------------------------
# MAIN            
if __name__ == "__main__":

    filename_in = '../work/VSM_INGV_20161214_20171227/VSM_input.txt'
    
    read_VSM_settings(filename_in)
    iVSM()