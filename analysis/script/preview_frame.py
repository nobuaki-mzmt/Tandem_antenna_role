"""
preview frame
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

f_name = "data_raw/Cop-for/control_FM_20/Cop_for_FM_220522_01.h5"
## load data
with h5py.File(f_name, "r") as f:
  locations = f['locations'][:]
  total_frame = locations.shape[0]

with h5py.File(f_name, "r") as f:
  locations = f["tracks"][:].T
  
fig, ax = plt.subplots()
ax.clear()  # Clear the previous plot
plot_posture(locations, 19045)
plt.gca().set_aspect('equal')
plt.show()

os.path.isfile(f_name)

f_name = "data_fmt/data_filter/Cop-for/control_FM_20/Cop_for_FM_220522_01.h5"
f_name = "data_fmt/data_filter/Ret-spe/antenna_FM_10/Rspe_55_F2M1_G_1.h5"
f_name = "data_fmt/data_filter/Ret-spe/control_FM_20/Rspe_55_FM_455_1.h5"

## load data
with h5py.File(f_name, "r") as f:
  locations = f['locations'][:]

def plot_one(frame):  
  fig, ax = plt.subplots()
  ax.clear()  # Clear the previous plot
  #plot_posture(locations, 49053)
  plot_posture(locations, frame)
  plt.gca().set_aspect('equal')
  plt.show()

plot_one(26972)




def plot_one(frame):  
    fig, ax = plt.subplots()
    ax.clear()  # Clear the previous plot
    # Assuming plot_posture and locations are defined elsewhere
    # plot_posture(locations, 49053)
    plot_posture(locations, frame)
    plt.gca().set_aspect('equal')
    #ax.invert_xaxis()  # Reverse axis
    ax.invert_yaxis()  
  
    # Remove axis labels and ticks
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_frame_on(False) 
    
    plt.show()


# Assuming plot_posture and locations are defined elsewhere
# Example usage:
plot_one(26972)
filename = "output/tandem_snapshot_frame53940_Rspe_55_FM_455_1"
plt.savefig(filename + '.pdf', bbox_inches='tight', pad_inches=0)
plt.savefig(filename + '.png', bbox_inches='tight', pad_inches=0, dpi=300)  # Adjust dpi as needed
