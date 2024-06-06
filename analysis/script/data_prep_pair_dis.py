"""
data_prep_heatmap.py
N. Mizumoto
This script reads all .h5 results from SLEAP and organize for the further analysis
"""

import sys
import os
import glob

import h5py

import numpy as np
from numpy.linalg import norm

import pandas as pd

import scipy
from scipy.interpolate import interp1d

import math

#0: antennatipr, 1: antennabaser, 2: antennatipl, 3: antennabasel
#4: headtip, 5: pronotumfront, 6: pronotumend, 7: abdomentip

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#
def data_preparation(in_dir, species, experiments, treatment, antenna):
  files = glob.glob(in_dir + "/*.h5")
  
  df = pd.DataFrame()
  
  for f_name in files:
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    print(pair_name)
    ## load data
    with h5py.File(f_name, "r") as f:
      locations = f['locations'][:]
      total_frame = locations.shape[0]
    
    fTip_mHead_dis = np.sqrt( (locations[:, 7, 0, 0] - locations[:, 4, 0, 1])**2 + (locations[:, 7, 1, 0] - locations[:, 4, 1, 1])**2 )
    fHead_mTip_dis = np.sqrt( (locations[:, 7, 0, 1] - locations[:, 4, 0, 0])**2 + (locations[:, 7, 1, 1] - locations[:, 4, 1, 0])**2 )
    center_dis     = np.sqrt( (locations[:, 6, 0, 1] - locations[:, 6, 0, 0])**2 + (locations[:, 6, 1, 1] - locations[:, 6, 1, 0])**2 )
    
    df_temp = {
      "frame": list(range(0,locations.shape[0],1)),
      "fTip_mHead_dis": fTip_mHead_dis.round(2),
      "fHead_mTip_dis": fHead_mTip_dis.round(2),
      "center_dis":     center_dis.round(2),
      "video": pair_name
    }
    df_temp = pd.DataFrame(df_temp)
    df = pd.concat([df, pd.DataFrame(df_temp)])
      
  filename = "pair_dis_" + species + "_" + os.path.basename(in_dir) + "_df.feather"
  df.reset_index().to_feather("data_fmt/" + filename)
    
  return 0
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def main():
  data_place_species = glob.glob("data_fmt/data_extract/*")
  
  for data_species_i in data_place_species:
    species = os.path.basename(data_species_i)
    data_place = glob.glob(data_species_i + "/*")
    
    for data_place_i in data_place:
      print(data_place_i)
      experiments = os.path.basename(data_place_i).split("_")[0]
      treatment   = os.path.basename(data_place_i).split("_")[1]
      antenna     = os.path.basename(data_place_i).split("_")[2]
      print(species + ", " + experiments + ", " + treatment + ", antenna:"+antenna)
      
      if treatment == "FM":
        data_preparation(data_place_i, species, experiments, treatment, antenna)
    
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
if __name__ == "__main__":
  main()
#------------------------------------------------------------------------------#
