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

#0: antennatipr, 1: antennamiddler, 2: antennabaser
#3: antennatipl, 4: antennamiddlel, 5: antennabasel
#6: headtip, 7: pronotumfront, 8: pronotumend
#9: abdomenfront, 10: abdomentip, 
#11: frontlegl, 12: middlelegr, 13: middlelegl
#14: hindlegr, 15: hindlegl, 16: frontlegr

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
def antena_body_distance(antenna_P, body_AB):
        # calculate the distance between line AB and point P
        # also obtain the nearest point on a line AB
        # using inner product of vector
        # ---XXX todo: if the AP and AB is parallel but P is not on AB, this function does not work.
        # ---However, I believe that this practically does not happen if manual analysis.
        # ---Thus, I leave this as it is. Maybe need to be fixed in the future.
        ap = antenna_P  - body_AB[0]
        bp = antenna_P  - body_AB[1]
        ab = body_AB[1] - body_AB[0]
        if np.dot(ab, ap) < 0:
            # A is the nearest
            nt_distance = norm(ap)
            nearest_ab_point = body_AB[0]
        elif np.dot(ab, bp) > 0:
            # B is the nearest
            nt_distance = norm(bp)
            nearest_ab_point = body_AB[1]
        else:
            # first obtain the nearest point on ab
            unit_vec_ab = ab/norm(ab)
            nearest_ab_point = body_AB[0] + unit_vec_ab*(np.dot(ap, ab)/norm(ab))
            nt_distance = norm(antenna_P-nearest_ab_point)
        return nt_distance, nearest_ab_point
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

def data_filter(in_dir):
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
      locations = locations[::2, :,:,:]
    
    print(f_name)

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

    
    hdf5_file_path = f_name.replace("raw", "filter")
    with h5py.File(hdf5_file_path, 'w') as hdf5_file:
      hdf5_file.create_dataset('locations', data=locations)

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#
def data_preparation(in_dir, out_dir = "data/"):
  experiments = os.path.basename(in_dir).split("_")[0]
  treatment = os.path.basename(in_dir).split("_")[1]
  antenna   = os.path.basename(in_dir).split("_")[2]
  print("experiments: " + experiments + ", treatment: " + treatment + ", antenna: "+antenna)
  if (treatment == "F") or (treatment == "M"):
    return
  
  files = glob.glob(in_dir + "/*.h5")
  df_pair_behavior = pd.DataFrame()
  df_video = pd.DataFrame()
  for f_name in files:
    print(f_name)
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    
    ## load data
    with h5py.File(f_name, "r") as f:
      locations = f['locations'][:]
      total_frame = locations.shape[0]
    
    ind_name = ["f", "m"]
    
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
    
    # dis between female-male
    #fm_center_dis = np.sqrt( (locations[:, 8, 0, 0] - locations[:, 8, 0, 1])**2 + 
    #  (locations[:, 8, 1, 0] - locations[:, 8, 1, 1])**2 )
    fTip_mHead_dis = np.sqrt( (locations[:, 10, 0, 0] - locations[:, 6, 0, 1])**2 + (locations[:, 10, 1, 0] - locations[:, 6, 1, 1])**2 )
    fHead_mTip_dis = np.sqrt( (locations[:, 10, 0, 1] - locations[:, 6, 0, 0])**2 + (locations[:, 10, 1, 1] - locations[:, 6, 1, 0])**2 )
    body_length_mean = np.mean(body_length)
    fTip_mHead_dis = fTip_mHead_dis / body_length_mean
    fHead_mTip_dis = fHead_mTip_dis / body_length_mean
    
    antenna_r_length = (antenna_r_length) / body_length_mean
    antenna_l_length = (antenna_l_length) / body_length_mean
    
    f_lead_tandem_frame = np.sum(fTip_mHead_dis < .75)
    m_lead_tandem_frame = np.sum(fHead_mTip_dis < .75)
    
    df_temp = {
        "video": pair_name,
        "antenna": antenna,
        "experiments": experiments,
        "total_frame": total_frame,
        "f_lead_tandem_frame": f_lead_tandem_frame,
        "m_lead_tandem_frame": m_lead_tandem_frame,
        "body_length_female": body_length[0],
        "body_length_male": body_length[1],
        "antenna_r_length_female": antenna_r_length[0],
        "antenna_r_length_male": antenna_r_length[1],
        "antenna_l_length_female": antenna_l_length[0],
        "antenna_l_length_male": antenna_l_length[1]
        }
    df_video = pd.concat([df_video, pd.DataFrame([df_temp])])
    
    leader = "female"
    if f_lead_tandem_frame/total_frame < .3:
      leader = "male"
      if m_lead_tandem_frame/total_frame < .3:
        continue

    ## generate dataframes
    for i_ind in range(locations.shape[3]):
      
      rotated_locations_head = head_centerize(locations, i_ind) # relative to head front
      rotated_locations_pron = body_centerize(locations, i_ind) # relative to pronotum front
      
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
      angle_partner_head2abd =  np.arctan2(rotated_locations_head[:, 10, 0, 1-i_ind] - rotated_locations_head[:, 6, 0, i_ind],
                                   rotated_locations_head[:, 10, 1, 1-i_ind] - rotated_locations_head[:, 6, 1, i_ind])
      
      center_x = locations[:, 8, 0, i_ind]
      center_y = locations[:, 8, 1, i_ind]
      next_step_length = np.append(np.sqrt( np.diff(center_x)**2 + np.diff(center_y)**2 ), np.nan)
      
      antenna_r_body_dis = next_step_length.copy()
      antenna_l_body_dis = next_step_length.copy()
      for i in range(locations.shape[0]):
        antenna_r_body_dis[i] = antena_body_distance(rotated_locations_head[i, 0, :, i_ind], [rotated_locations_head[i, 9, :, 1-i_ind], rotated_locations_head[i, 10, :, 1-i_ind]])[0] 
        antenna_l_body_dis[i] = antena_body_distance(rotated_locations_head[i, 3, :, i_ind], [rotated_locations_head[i, 9, :, 1-i_ind], rotated_locations_head[i, 10, :, 1-i_ind]])[0] 
      antenna_r_body_dis = antenna_r_body_dis / body_length_mean
      antenna_l_body_dis = antenna_l_body_dis / body_length_mean
      
      antenna_r_tip_dis = np.sqrt( (rotated_locations_head[:, 10, 0, 0] - rotated_locations_head[:, 0, 0, 1])**2 + (rotated_locations_head[:, 10, 1, 0] - rotated_locations_head[:, 0, 1, 1])**2 )
      antenna_l_tip_dis = np.sqrt( (rotated_locations_head[:, 10, 0, 0] - rotated_locations_head[:, 3, 0, 1])**2 + (rotated_locations_head[:, 10, 1, 0] - rotated_locations_head[:, 3, 1, 1])**2 )
      antenna_r_tip_dis = antenna_r_tip_dis / body_length_mean
      antenna_l_tip_dis = antenna_l_tip_dis / body_length_mean
      
      df_temp = {
        "frame": list(range(0,rotated_locations_head.shape[0],1)),
        "angle_antenna_r": angle_antenna_r.round(2),
        "angle_antenna_l": angle_antenna_l.round(2),
        "head_angle":      head_angle.round(2),
        "next_step_length": next_step_length.round(2),
        "fTip_mHead_dis": fTip_mHead_dis.round(2),
        "fHead_mTip_dis": fHead_mTip_dis.round(2),
        "angle_partner_head2abd": angle_partner_head2abd.round(2),
        "antenna_r_body_dis": antenna_r_body_dis.round(2),
        "antenna_l_body_dis": antenna_l_body_dis.round(2),
        "antenna_r_tip_dis": antenna_r_tip_dis.round(2),
        "antenna_l_tip_dis": antenna_l_tip_dis.round(2),
        "leader": leader,
        "sex": ind_name[i_ind],
        "video": pair_name
        }
      df_temp = pd.DataFrame(df_temp)
      df_pair_behavior = pd.concat([df_pair_behavior, pd.DataFrame(df_temp)])
    
  filename = "df_pair_behavior_" + os.path.basename(in_dir) + ".h5"
  df_pair_behavior.to_hdf(out_dir + filename, key = "df_pair_behavior", mode='w',  complevel=9, complib='zlib')
  
  return df_video
#------------------------------------------------------------------------------#

def main_data_filter():
  data_place = glob.glob("data_raw/*")
  for data_place_i in data_place:
    print(data_place_i)
    data_filter(in_dir = data_place_i)

"""

#------------------------------------------------------------------------------#
def main():
  data_place = glob.glob("data_filter/*")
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
  idir = "data_raw"
  odir = "data_filter"
  data_place = glob.glob(idir + "/*")
  print(data_place)
  for data_place_i in data_place:
    print(data_place_i)
    data_place_i = data_place_i.replace("\\", os.sep)
    data_preparation(in_dir = data_place_i, out_dir = odir)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
if __name__ == "__main__":
    main_data_filter()
#------------------------------------------------------------------------------#
