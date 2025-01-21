"""
data_prep_filtering.py
N. Mizumoto

This script reads all .h5 results from SLEAP and organize for the further analysis
This has two main function
1. data_filter()
This performs interpolation, filling, and smoothing to process the tracking results. Output -> data_filter
2. data_extract()
This script extracts body part data which is in our interests of the analysis, including
  antennatipr, antennabaser, antennatipl, antennabasel, headtip, pronotumfront,
  pronotumend, abdomentip
Also, measure the body size and antenna length of each termite.

Note on body part place
0: antennatipr, 1: antennamiddler, 2: antennabaser
3: antennatipl, 4: antennamiddlel, 5: antennabasel
6: headtip, 7: pronotumfront, 8: pronotumend
9: abdomenfront, 10: abdomentip, 
11: frontlegl, 12: middlelegr, 13: middlelegl
14: hindlegr, 15: hindlegl, 16: frontlegr
"""

import sys
import glob
import os

import pandas as pd

import h5py

import numpy as np
from numpy.linalg import norm
import scipy
from scipy.interpolate import interp1d

import pickle

import math

#------------------------------------------------------------------------------#
# interpolate the data
#------------------------------------------------------------------------------#
def fill_missing(Y, kind="linear"):
    initial_shape = Y.shape
    Y = Y.reshape((initial_shape[0], -1))
    # Interpolate along each slice.
    for i in range(Y.shape[-1]):
        y = Y[:, i]
        # Build interpolant.
        x = np.flatnonzero(~np.isnan(y))
        if len(x) > 3:
          f = interp1d(x, y[x], kind=kind, fill_value=np.nan, bounds_error=False)
          # Fill missing
          xq = np.flatnonzero(np.isnan(y))
          y[xq] = f(xq)
          # Fill leading or trailing NaNs with the nearest non-NaN values
          mask = np.isnan(y)
          y[mask] = np.interp(np.flatnonzero(mask), np.flatnonzero(~mask), y[~mask])
          Y[:, i] = y
          if sum(np.isnan(y)) > 0:
            print("error"+str(i))
            print("error"+(i))
    # Restore to initial shape.
    Y = Y.reshape(initial_shape)
    return Y
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def data_filter(in_dir, dish_size, species):
  experiments = os.path.basename(in_dir).split("_")[0]
  files = glob.glob(in_dir + "/*.h5")
  df_pair_behavior = pd.DataFrame()
  df_video = pd.DataFrame()
  antenna   = os.path.basename(in_dir).split("_")[2]
  for f_name in files:
    ## load data
    with h5py.File(f_name, "r") as f:
      dset_names = list(f.keys())
      locations = f["tracks"][:].T
      node_names = [n.decode() for n in f["node_names"][:]]
    
    if locations.shape[3] > 2:
      locations = locations[:,:,:,0:2]
    
    # downsample to 30FPS
    if experiments == 'control':
      if species != "Hod-sjo":
        locations = locations[::2, :,:,:]
    
    print(f_name)

    ## processing locations
    # data filling
    locations = fill_missing(locations)
    
    # scaling in mm (2000 pixels = dish_size)
    locations[:, :, :, :] = locations[:, :, :, :] / 2000 * dish_size
    
    # filtering
    for i_ind in range(locations.shape[3]):
      for i_coord in range(locations.shape[2]):
        for i_nodes in range(locations.shape[1]):
          locations[:, i_nodes, i_coord, i_ind] = scipy.signal.medfilt( locations[:, i_nodes, i_coord, i_ind], 5)
    
    if (antenna == "00"):
      locations[:, 0, :, 1] = np.nan
      locations[:, 1, :, 1] = np.nan
      locations[:, 3, :, 1] = np.nan
      locations[:, 4, :, 1] = np.nan
    elif (antenna == "10"):
      locations[:, 0, :, 1] = np.nan
      locations[:, 1, :, 1] = np.nan
    elif (antenna == "15"):
      locations[:, 0, :, 1] = locations[:, 1, :, 1]

    
    hdf5_file_path = f_name.replace("raw", "fmt/data_filter")
    with h5py.File(hdf5_file_path, 'w') as hdf5_file:
      hdf5_file.create_dataset('locations', data=locations)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def data_extract(in_dir, species, experiments, treatment, antenna):
  files = glob.glob(in_dir + "/*.h5")
  
  df_bl_al   = pd.DataFrame()
  
  for f_name in files:
    print(f_name)
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    
    ## load data
    with h5py.File(f_name, "r") as f:
      locations = f['locations'][:]
      total_frame = locations.shape[0]
    
    # measure body length and antenna length
    body_length, antenna_r_length, antenna_l_length = [], [], []
    for ind_i in range(locations.shape[3]):
      body_length_temp = ( 
        np.sqrt( (locations[:, 6, 0, ind_i] - locations[:, 7, 0, ind_i])**2 +
              (locations[:, 6, 1, ind_i] - locations[:, 7, 1, ind_i])**2) +
        np.sqrt( (locations[:, 7, 0, ind_i] - locations[:, 8, 0, ind_i])**2 +
              (locations[:, 7, 1, ind_i] - locations[:, 8, 1, ind_i])**2) +
        np.sqrt( (locations[:, 8, 0, ind_i] - locations[:, 9, 0, ind_i])**2 +
              (locations[:, 8, 1, ind_i] - locations[:, 9, 1, ind_i])**2) +
        np.sqrt( (locations[:, 9, 0, ind_i] - locations[:, 10, 0, ind_i])**2 +
              (locations[:, 9, 1, ind_i] - locations[:, 10, 1, ind_i])**2) 
      )
      body_length = np.append(body_length, np.mean(body_length_temp))
      
      antenna_r_length_temp = ( 
        np.sqrt( (locations[:, 0, 0, ind_i] - locations[:, 1, 0, ind_i])**2 +
              (locations[:, 0, 1, ind_i] - locations[:, 1, 1, ind_i])**2) +
        np.sqrt( (locations[:, 1, 0, ind_i] - locations[:, 2, 0, ind_i])**2 +
              (locations[:, 1, 1, ind_i] - locations[:, 2, 1, ind_i])**2)  
      )
      antenna_r_length = np.append(antenna_r_length, np.mean(antenna_r_length_temp))
    
      antenna_l_length_temp = ( 
        np.sqrt( (locations[:, 3, 0, ind_i] - locations[:, 4, 0, ind_i])**2 +
              (locations[:, 3, 1, ind_i] - locations[:, 4, 1, ind_i])**2) +
        np.sqrt( (locations[:, 4, 0, ind_i] - locations[:, 5, 0, ind_i])**2 +
              (locations[:, 4, 1, ind_i] - locations[:, 5, 1, ind_i])**2)  
      )
      antenna_l_length = np.append(antenna_l_length, np.mean(antenna_l_length_temp))
    if treatment == "F":
      body_length      = np.append(body_length, np.nan)
      antenna_r_length = np.append(antenna_r_length, np.nan)
      antenna_l_length = np.append(antenna_l_length, np.nan)
    if treatment == "M":
      body_length      = np.append(np.nan, body_length)
      antenna_r_length = np.append(np.nan, antenna_r_length)
      antenna_l_length = np.append(np.nan, antenna_l_length)

    df_temp = {
        "video":       pair_name,
        "species":     species,
        "antenna":     antenna,
        "experiments": experiments,
        "total_frame": total_frame,
        "body_length_female": body_length[0],
        "body_length_male": body_length[1],
        "antenna_r_length_female": antenna_r_length[0],
        "antenna_r_length_male": antenna_r_length[1],
        "antenna_l_length_female": antenna_l_length[0],
        "antenna_l_length_male": antenna_l_length[1]
        }
    df_bl_al = pd.concat([df_bl_al, pd.DataFrame([df_temp])])
    
    # summarize data
    locations = locations[:, [0, 2, 3, 5, 6, 7, 8, 10], :, :]

    hdf5_file_path = f_name.replace("filter", "extract")
    with h5py.File(hdf5_file_path, 'w') as hdf5_file:
      hdf5_file.create_dataset('locations', data=locations)
    
  return df_bl_al
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def main_data_filter(place=None):
  if place is None:
    place = "data_raw/*"
  else:
    place = "data_raw/" + place + "/*"
  data_place_species = glob.glob(place)
  for data_place_species_i in data_place_species:
    print(data_place_species_i)
    species = os.path.basename(data_place_species_i)
    data_place = glob.glob(data_place_species_i + "/*")
    for data_place_i in data_place:
      print(data_place_i)
      if (species == "Ret-spe"):
        dish_size = 55
      else:
        dish_size = 90
      
      data_filter(in_dir = data_place_i, dish_size = dish_size, species = species)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def main_data_extract():
  df_bl_al = pd.DataFrame()
  data_place_species = glob.glob("data_fmt/data_filter/*")
  
  for data_species_i in data_place_species:
    species = os.path.basename(data_species_i)
    data_place = glob.glob(data_species_i + "/*")
    
    for data_place_i in data_place:
      print(data_place_i)
      experiments = os.path.basename(data_place_i).split("_")[0]
      treatment   = os.path.basename(data_place_i).split("_")[1]
      antenna     = os.path.basename(data_place_i).split("_")[2]
      print(species + ", " + experiments + ", " + treatment + ", antenna:"+antenna)
      df_temp = data_extract(data_place_i, species, experiments, treatment, antenna)
      
      df_bl_al = pd.concat([df_bl_al, pd.DataFrame(df_temp)])
  
  csv_file_path = "data_fmt/df_bl_al.csv"
  df_bl_al.to_csv(csv_file_path, index=False)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
if __name__ == "__main__":
    main_data_filter()
    main_data_extract()
#------------------------------------------------------------------------------#
