"""
produce animation
"""

import os
import math
import glob
import h5py
import numpy as np
from numpy.linalg import norm
from scipy.interpolate import interp1d

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.animation as animation
cmap_viridis = cm.get_cmap('viridis')


#------------------------------------------------------------------------------#
# show snapshot of the whole body posture
#------------------------------------------------------------------------------#
def plot_posture(loc, i):
  for ind_i in range(loc.shape[3]):
    plt.plot(loc[i, 0:3, 0, ind_i], loc[i, 0:3, 1, ind_i], '-o', c=cmap_viridis(ind_i/2), markersize=0, linewidth=0.5)
    plt.plot(loc[i, 3:6, 0, ind_i], loc[i, 3:6, 1, ind_i], '-o', c=cmap_viridis(ind_i/2), markersize=0, linewidth=0.5)
    plt.plot(loc[i, (2,6,5), 0, ind_i], loc[i, (2,6,5), 1, ind_i], '-o', c=cmap_viridis(ind_i/2), markersize=0, linewidth=0.5)
    plt.plot(loc[i, 6:11, 0, ind_i], loc[i, 6:11, 1, ind_i], '-o', c=cmap_viridis(ind_i/2), markersize=0, linewidth=0.5)
    for i_leg in range(11,17):
      plt.plot(loc[i, (8, i_leg), 0, ind_i], loc[i, (8, i_leg), 1, ind_i], '-o', c=cmap_viridis(ind_i/2), markersize=0, linewidth=0.5)
    plt.scatter(loc[i, :, 0, ind_i], loc[i, :, 1, ind_i], color=cmap_viridis(ind_i/2), edgecolors='black')
    plt.plot(0, 0, '+', c="red", markersize=5)
  #plt.gca().set_aspect('equal')
#------------------------------------------------------------------------------#


#0: antennatipr, 1: antennamiddler, 2: antennabaser
#3: antennatipl, 4: antennamiddlel, 5: antennabasel
#6: headtip, 7: pronotumfront, 8: pronotumend
#9: abdomenfront, 10: abdomentip, 
#11: frontlegl, 12: middlelegr, 13: middlelegl
#14: hindlegr, 15: hindlegl, 16: frontlegr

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
# animation
#------------------------------------------------------------------------------#
def produce_animation(file_name, loc, num_frames, interval, plot_lim):
  fig, ax = plt.subplots()
  import matplotlib.animation as animation
  def update(i):
    ax.clear()  # Clear the previous plot
    plot_posture(loc, i)
    plt.gca().set_aspect('equal')
    ax.set_xlim(-plot_lim, plot_lim)
    ax.set_ylim(-plot_lim, plot_lim)
    ax.set_title(os.path.basename(file_name))
    ax.text(0.1, 0.95, f'Frame {i}', transform=ax.transAxes, ha='center', fontsize=9)
  animation = animation.FuncAnimation(fig, update, frames=num_frames, interval=interval)
  animation.save(file_name, writer='ffmpeg')
#------------------------------------------------------------------------------# 

#------------------------------------------------------------------------------#
# output animation (whole-body)
#------------------------------------------------------------------------------#
def whole_body_animation():
  in_dir = "data/filled-h5"
  files = glob.glob(in_dir + "/*.h5")
  for f_name in files:
    print(f_name)
    with h5py.File(f_name, "r") as f:
      locations = f["locations"][:]
      node_names = [n.decode() for n in f["node_names"][:]]
      ind_name = [n.decode() for n in f["ind_name"][:]]
      body_length = f["body_length"][:]

    for i_ind in range(locations.shape[3]):
      out_f_name = os.path.basename(f_name.replace("_filled.h5", "_"+ind_name[i_ind]+".mp4"))
      out_f_name = "img/animation/wholebody/" + out_f_name
      rotated_locations = body_centerize(locations, i_ind)
      produce_animation(out_f_name ,rotated_locations, 1800, 50, 5)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# output animation (head)
#------------------------------------------------------------------------------#
def head_animation():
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
      
      files =  glob.glob(data_place_i + "/*")
      
      for f_name in files:
        print(f_name)
        with h5py.File(f_name, "r") as f:
          locations = f["locations"][:]
        
        for i_ind in range(locations.shape[3]):
          out_f_name = os.path.basename(f_name.replace(".h5", "_head_"+ str(i_ind) + ".mp4"))
          out_f_name = "output/animation/head/" + out_f_name
          rotated_locations = head_centerize(locations, i_ind)
          produce_animation(out_f_name ,rotated_locations, 1800, 50, 3)

#------------------------------------------------------------------------------#

#whole_body_animation()
head_animation()
