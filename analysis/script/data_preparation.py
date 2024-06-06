"""
data_preparation.py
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
# get center and rotation for whole body
#------------------------------------------------------------------------------#
def body_centerize(loc, f_ind):
  # pronotum front (7) - pronotum end (8)
  dir_vec = loc[:, 7, :, f_ind] - loc[:, 8, :, f_ind]
  #center_vec = loc[:, 8, :, f_ind] + dir_vec / 2
  center_vec = loc[:, 7, :, f_ind]
  relative_loc = loc.copy()
  for i_ind in range(loc.shape[3]):
    for i_nodes in range(loc.shape[1]):
      relative_loc[:, i_nodes, :, i_ind] = loc[:, i_nodes, :, i_ind] - center_vec
  rotated_loc = relative_loc.copy()
  for i_ind in range(loc.shape[3]):
    for i_nodes in range(loc.shape[1]):
      input_vectors = relative_loc[:, i_nodes, :, i_ind]
      
      angle_rad_input = np.arctan2(input_vectors[:, 1], input_vectors[:, 0])
      angle_rad_dir   = np.arctan2(dir_vec[:, 1], dir_vec[:, 0])
      new_angle = angle_rad_input - angle_rad_dir + math.pi/2
      
      new_angle[new_angle > math.pi] -= 2*math.pi
      new_angle[new_angle < -math.pi] += 2*math.pi
      
      v_lengths = np.linalg.norm(input_vectors, axis=1)
    
      rotated_loc[:, i_nodes, :, i_ind] = np.column_stack((v_lengths*np.cos(new_angle), v_lengths*np.sin(new_angle)))
  return(rotated_loc)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# get center and rotation for head
#------------------------------------------------------------------------------#
def head_centerize(loc, f_ind):
  # head front (6) - pronotum front (7)
  dir_vec = loc[:, 6, :, f_ind] - loc[:, 7, :, f_ind]
  #center_vec = loc[:, 7, :, f_ind] + dir_vec / 2
  center_vec = loc[:, 6, :, f_ind]
  relative_loc = loc.copy()
  for i_ind in range(loc.shape[3]):
    for i_nodes in range(loc.shape[1]):
      relative_loc[:, i_nodes, :, i_ind] = loc[:, i_nodes, :, i_ind] - center_vec
  rotated_loc = relative_loc.copy()
  for i_ind in range(loc.shape[3]):
    for i_nodes in range(loc.shape[1]):
      input_vectors = relative_loc[:, i_nodes, :, i_ind]
      
      angle_rad_input = np.arctan2(input_vectors[:, 1], input_vectors[:, 0])
      angle_rad_dir   = np.arctan2(dir_vec[:, 1], dir_vec[:, 0])
      new_angle = angle_rad_input - angle_rad_dir + math.pi/2
      
      new_angle[new_angle > math.pi] -= 2*math.pi
      new_angle[new_angle < -math.pi] += 2*math.pi
      
      v_lengths = np.linalg.norm(input_vectors, axis=1)
    
      rotated_loc[:, i_nodes, :, i_ind] = np.column_stack((v_lengths*np.cos(new_angle), v_lengths*np.sin(new_angle)))
  return(rotated_loc)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#
def data_preparation(in_dir, out_dir = "data/"):
  experiments = os.path.basename(in_dir).split("_")[0]
  
  files = glob.glob(in_dir + "/*.h5")
  df = pd.DataFrame()
  df_video = pd.DataFrame()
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
      locations = locations[::2, :,:,:]
    
    print(f_name)
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    
    ## processing locations
    # data filling
    locations = fill_missing(locations)
    
    # scaling in mm (2000 pixels = 55 mm)
    locations[:, :, :, :] = locations[:, :, :, :] / 2000 * 55
    
    # filtering
    for i_ind in range(locations.shape[3]):
      for i_coord in range(locations.shape[2]):
        for i_nodes in range(locations.shape[1]):
          locations[:, i_nodes, i_coord, i_ind] = scipy.signal.medfilt( locations[:, i_nodes, i_coord, i_ind], 5)
    
    # obtain meta data
    treatment = pair_name.split("_")[2]
    antenna = "full"
    ind_name = ["f", "m"]
    if treatment == "F":
      ind_name = ["f"]
    elif treatment == "M":
      ind_name = ["m"]
    else:
      if treatment == "F2M0":
        antenna = 0
      elif treatment == "F2M1":
        antenna = 1
      elif treatment == "F2M15":
        antenna = 15
      treatment = "FM"


    # measure body length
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
      
      antenna_r_length.append( 
        np.sqrt( (locations[:, 0, 0, ind_i] - locations[:, 1, 0, ind_i])**2 +
              (locations[:, 0, 1, ind_i] - locations[:, 1, 1, ind_i])**2) +
        np.sqrt( (locations[:, 1, 0, ind_i] - locations[:, 2, 0, ind_i])**2 +
              (locations[:, 1, 1, ind_i] - locations[:, 2, 1, ind_i])**2)  
      )
    
      antenna_l_length.append( 
        np.sqrt( (locations[:, 3, 0, ind_i] - locations[:, 4, 0, ind_i])**2 +
              (locations[:, 3, 1, ind_i] - locations[:, 4, 1, ind_i])**2) +
        np.sqrt( (locations[:, 4, 0, ind_i] - locations[:, 5, 0, ind_i])**2 +
              (locations[:, 4, 1, ind_i] - locations[:, 5, 1, ind_i])**2)  
      )
    
    # dis between female-male
    if treatment == "FM":
      #fm_center_dis = np.sqrt( (locations[:, 8, 0, 0] - locations[:, 8, 0, 1])**2 + 
      #  (locations[:, 8, 1, 0] - locations[:, 8, 1, 1])**2 )
      fTip_mHead_dis = np.sqrt( (locations[:, 10, 0, 0] - locations[:, 6, 0, 1])**2 + (locations[:, 10, 1, 0] - locations[:, 6, 1, 1])**2 )
      fHead_mTip_dis = np.sqrt( (locations[:, 10, 0, 1] - locations[:, 6, 0, 0])**2 + (locations[:, 10, 1, 1] - locations[:, 6, 1, 0])**2 )
      body_length_mean = np.mean(body_length)
      fTip_mHead_dis = fTip_mHead_dis / body_length_mean
      fHead_mTip_dis = fHead_mTip_dis / body_length_mean
      
      f_lead_tandem_frame = np.sum(fTip_mHead_dis < 1)
      m_lead_tandem_frame = np.sum(fHead_mTip_dis < 1)
      
    else:
      fm_center_dis = np.array(np.nan)
      fTip_mHead_dis = np.array(np.nan)
    

    ## generate dataframes
    for i_ind in range(locations.shape[3]):
      
      rotated_locations_head = head_centerize(locations, i_ind) # relative to head front
      rotated_locations_pron = body_centerize(locations, i_ind) # relative to pronotum front
      
      if antenna == 0 and i_ind == 1:
        rotated_locations_head[:, 0, :, i_ind] = np.nan
        rotated_locations_head[:, 1, :, i_ind] = np.nan
        rotated_locations_head[:, 3, :, i_ind] = np.nan
        rotated_locations_head[:, 4, :, i_ind] = np.nan
      elif antenna == 1 and i_ind == 1:
        rotated_locations_head[:, 0, :, i_ind] = np.nan
        rotated_locations_head[:, 1, :, i_ind] = np.nan
      elif antenna == 15 and i_ind == 1:
        rotated_locations_head[:, 1, :, i_ind] = np.nan

      relative_antennabaser_x = rotated_locations_head[:, 2, 0, i_ind]
      relative_antennabaser_y = rotated_locations_head[:, 2, 1, i_ind]
      relative_antennatipr_x = rotated_locations_head[:, 0, 0, i_ind]
      relative_antennatipr_y = rotated_locations_head[:, 0, 1, i_ind]
      relative_antennabasel_x = rotated_locations_head[:, 5, 0, i_ind]
      relative_antennabasel_y = rotated_locations_head[:, 5, 1, i_ind]
      relative_antennatipl_x = rotated_locations_head[:, 3, 0, i_ind]
      relative_antennatipl_y = rotated_locations_head[:, 3, 1, i_ind]
      
      angle_antenna_r =  np.arctan2(relative_antennatipr_y - relative_antennabaser_y,
                                   relative_antennatipr_x - relative_antennabaser_x) - math.pi/2
      angle_antenna_l =  np.arctan2(relative_antennatipl_y - relative_antennabasel_y,
                                   relative_antennatipl_x - relative_antennabasel_x) - math.pi/2
      angle_antenna_r[angle_antenna_r < - math.pi] = angle_antenna_r[angle_antenna_r < - math.pi] + math.pi*2
      angle_antenna_l[angle_antenna_l < - math.pi] = angle_antenna_l[angle_antenna_l < - math.pi] + math.pi*2
      
      relative_head_x = rotated_locations_pron[:, 6, 0, i_ind]
      relative_head_y = rotated_locations_pron[:, 6, 1, i_ind]
      
      head_angle = np.arctan2(rotated_locations_pron[:, 6, 1, i_ind], rotated_locations_pron[:, 6, 0, i_ind]) - math.pi/2
      head_angle[head_angle < - math.pi] = head_angle[head_angle < - math.pi] + math.pi*2
      
      #plt.figure()
      #plt.hist(head_angle)
      #plt.show()
      
      #head_x = locations[:, 6, 0, i_ind]
      #head_y = locations[:, 6, 1, i_ind]
      #abdomen_x = locations[:, 10, 0, i_ind]
      #abdomen_y = locations[:, 10, 1, i_ind]
      if treatment == "FM":
        angle_partner_head2abd =  np.arctan2(rotated_locations_head[:, 10, 0, 1-i_ind] - rotated_locations_head[:, 6, 0, i_ind],
                                     rotated_locations_head[:, 10, 1, 1-i_ind] - rotated_locations_head[:, 6, 1, i_ind])
      else:
        angle_partner_head2abd = np.array(np.nan)
      
      center_x = locations[:, 8, 0, i_ind]
      center_y = locations[:, 8, 1, i_ind]
      next_step_length = np.append(np.sqrt( np.diff(center_x)**2 + np.diff(center_y)**2 ), np.nan)
      
     
      

      df_temp = {
        "frame": list(range(0,rotated_locations_head.shape[0],1)),
        "angle_antenna_r": angle_antenna_r.round(2),
        "angle_antenna_l": angle_antenna_l.round(2),
        "head_angle":      head_angle.round(2),
        "next_step_length": next_step_length.round(2),
        "fTip_mHead_dis": fTip_mHead_dis.round(2),
        "angle_partner_head2abd": angle_partner_head2abd.round(2),
        "sex": ind_name[i_ind],
        "video": pair_name
        }
      df_temp = pd.DataFrame(df_temp)
      df = pd.concat([df, pd.DataFrame(df_temp)])
    
    if treatment == "FM":
      df_temp = {
          "video": pair_name,
          "antenna": antenna,
          "experiments": experiments,
          "total_frame": rotated_locations_head.shape[0],
          "f_lead_tandem_frame": f_lead_tandem_frame,
          "m_lead_tandem_frame": m_lead_tandem_frame,
          "body_length_female": body_length[0],
          "body_length_male": body_length[1]
          }
      df_video = pd.concat([df_video, pd.DataFrame([df_temp])])
  
  filename = os.path.basename(in_dir) + "_df.h5"
  df.to_hdf(out_dir + filename, key = "df", mode='w',  complevel=9, complib='zlib')
  
  return df_video
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def main():
  data_place = glob.glob("data/raw-h5/*")
  df_video = pd.DataFrame()
  for data_place_i in data_place:
    print(data_place_i)
    df_temp = data_preparation(in_dir = data_place_i)
    df_video = pd.concat([df_video, pd.DataFrame(df_temp)])
  
  csv_file_path = "data/df_video.csv"
  df_video.to_csv(csv_file_path, index=False)

  
    
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
"""
def main():
  if len(sys.argv) < 2:
    print("No input/output foldier")
    return
  idir = sys.argv[1]
  odir = sys.argv[2]
  data_place = glob.glob(idir + "/*")
  for data_place_i in data_place:
    print(data_place_i)
    data_preparation(in_dir = data_place_i, out_dir = odir)
"""
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
if __name__ == "__main__":
    main()
#------------------------------------------------------------------------------#
