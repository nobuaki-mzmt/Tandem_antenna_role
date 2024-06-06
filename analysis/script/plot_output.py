"""

"""

import os
import sys
import glob
import h5py

import math
pi = math.pi

import numpy as np
from numpy.linalg import norm
from scipy.interpolate import interp1d
import pandas as pd

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.animation as animation
cmap_viridis = cm.get_cmap('viridis')

sys.path.append('script/python')


#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
sex_label = ["Female", "Male"]
def plot_head_angle_dist(df, plot_size=(6,3)):
  plt.figure(figsize = plot_size)
  plt.hist(df["head_angle"], bins=50)
  #plt.xlim(-2.5,2.5)
  #plt.ylim(-0.5,2.5)
  #plt.xlabel("x (mm)")
  #plt.ylabel("y (mm)")
  #plt.gca().set_aspect('equal')

def plot_antenna_angle_dist(df, plot_size=(6,3)):
  plt.figure(figsize = plot_size)
  if df["angle_antenna_r"].sum() > 0:
    plt.hist(df["angle_antenna_r"], bins=50)
  plt.hist(df["angle_antenna_l"], bins=50)
  #plt.xlim(-2.5,2.5)
  #plt.ylim(-0.5,2.5)
  #plt.xlabel("x (mm)")
  #plt.ylabel("y (mm)")
  #plt.gca().set_aspect('equal')

def plot_average_over_dis(df, leader, y_label, plot_line = "-"):
  df_temp = df[df["leader"] == leader]
  for ind_i in range(len(ind_name)):
    df_sub = df_temp[df_temp["sex"] == ind_name[ind_i]]
    df_sub = df_sub.copy()
    if leader == "female":
      df_sub["fTip_mHead_dis"] = df_sub["fTip_mHead_dis"].round(1)
      grouped_data = df_sub.groupby('fTip_mHead_dis')[y_label]
      mean_values = grouped_data.mean()
      #std_err_values = grouped_data.sem() 
      #std_err_values = grouped_data.std() 
      std_err_values = grouped_data.apply(lambda fTip_mHead_dis: fTip_mHead_dis.sem() * 1.96)  # 95% confidence interval
      plt.xlabel('fTip_mHead dis (bl)')
    else:
      df_sub["fHead_mTip_dis"] = df_sub["fHead_mTip_dis"].round(1)
      grouped_data = df_sub.groupby('fHead_mTip_dis')[y_label]
      mean_values = grouped_data.mean()
      #std_err_values = grouped_data.sem() 
      #std_err_values = grouped_data.std() 
      std_err_values = grouped_data.apply(lambda fTip_mHead_dis: fTip_mHead_dis.sem() * 1.96)  # 95% confidence interval
      plt.xlabel('mTip_fHead dis (bl)')
    plt.plot(mean_values.index, mean_values.values, color=sex_color[ind_i], label = sex_label[ind_i], linestyle = plot_line)
    plt.fill_between(mean_values.index, mean_values - std_err_values, mean_values + std_err_values, alpha=0.2, color=sex_color[ind_i], label = '')

# distance vs speed
def plot_dis_vs_speed(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'next_step_length')
  plt.ylabel('Next step length (bl)')
  plt.title(treat_name)
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(0,0.8)
  legend = plt.legend(fontsize='small')
  plt.legend([line for line in plt.gca().get_lines() if line.get_label() != ''], [line.get_label() for line in plt.gca().get_lines() if line.get_label() != ''], fontsize='small')


# angle
def plot_antenna_angle_vs_speed(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'angle_antenna_r', "-")
  plot_average_over_dis(df, leader, 'angle_antenna_l', "--")
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(-1,1)
  plt.xlabel('fTip_mHead dis (bl)')
  plt.ylabel('Antenna angle (rad)')
  plt.title(treat_name)
  plt.legend(fontsize='small')
  plt.legend([line for line in plt.gca().get_lines() if line.get_label() != ''], [line.get_label() for line in plt.gca().get_lines() if line.get_label() != ''], fontsize='small')

# distance vs antenna move (angle)
def plot_antenna_move_vs_dis(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'antenna_move_r', "-")
  plot_average_over_dis(df, leader, 'antenna_move_l', "--")
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(0,0.4)
  plt.xlabel('fTip_mHead dis (bl)')
  plt.ylabel('Antenna moved angle (rad)')
  plt.title(treat_name)
  plt.legend(fontsize='small')
  plt.legend([line for line in plt.gca().get_lines() if line.get_label() != ''], [line.get_label() for line in plt.gca().get_lines() if line.get_label() != ''], fontsize='small')

# f-m dis change
def plot_dis_change_vs_dis(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'dis_change')
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(-.01,0.01)
  plt.xlabel('fTip_mHead dis (bl)')
  plt.ylabel('Change of the distance at the next frame (bl)')
  plt.title(treat_name)
  plt.axhline(0, color='black', linestyle='--')

# head-tip dis vs antenna-body dis
def plot_antennabodydis_vs_dis(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'antenna_r_body_dis', "-")
  plot_average_over_dis(df, leader, 'antenna_l_body_dis', "--")
  plt.ylabel('Antenna-Body distance (bl)')
  plt.title(treat_name)
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(0,2)
  plt.legend(fontsize='small')
  plt.legend([line for line in plt.gca().get_lines() if line.get_label() != ''], [line.get_label() for line in plt.gca().get_lines() if line.get_label() != ''], fontsize='small')

# head-tip dis vs antenna-tip dis
def plot_antennatipdis_vs_dis(df, leader):
  #plt.figure()
  plot_average_over_dis(df, leader, 'antenna_r_tip_dis', "-")
  plot_average_over_dis(df, leader, 'antenna_l_tip_dis', "--")
  plt.ylabel('Antenna-Tip distance (bl)')
  plt.title(treat_name)
  plt.xlim(0,xlim_max_fmdis)
  plt.ylim(0,2)
  plt.legend(fontsize='small')
  plt.legend([line for line in plt.gca().get_lines() if line.get_label() != ''], [line.get_label() for line in plt.gca().get_lines() if line.get_label() != ''], fontsize='small')


#------------------------------------------------------------------------------#

files = glob.glob("data" + "/df_pair_behavior*.h5")
xlim_max_fmdis = 2
sex_color = [plt.cm.viridis(0), plt.cm.viridis(0.5)]

antenna_length = 0.352
antenna_half_length = 0.120

for f_name in files:
  df = pd.read_hdf(f_name, key='df_pair_behavior')
  treat_name = os.path.basename(f_name.replace(".h5", ""))
  treat_name = treat_name.replace("df_pair_behavior_", "")
  antenna = treat_name.split("_")[2]
  
  # compute antenna move in angle
  antenna_move_r = np.append( abs(np.diff(df["angle_antenna_r"])), np.nan)
  antenna_move_l = np.append( abs(np.diff(df["angle_antenna_l"])), np.nan)
  shift = df["frame"].shift(periods=-1)
  antenna_move_r[shift == 0] = np.nan
  antenna_move_l[shift == 0] = np.nan
  df.loc[:, "antenna_move_r"] = antenna_move_r
  df.loc[:, "antenna_move_l"] = antenna_move_l
  
  # compute the changes of head-tip distance
  dis_temp = np.append(np.nan, np.diff(df.loc[:, "fTip_mHead_dis"]))
  dis_temp[df["frame"]==0] = np.nan
  df.loc[:, "dis_change"] = -dis_temp
  
  ind_name = ["f", "m"]
  
  # plot
  if antenna == "00":
    plot_leader = "male"
  else:
    plot_leader = "female"
  
  fig_width  = 4
  fig_height = 4
  file_type = ".png"
  
  plt.figure(figsize=(fig_width, fig_height))
  plot_dis_vs_speed(df, leader=plot_leader)
  plt.axvline(x=antenna_length, color='green', linestyle='--', label='antenna length')
  plt.savefig('output/speed-dis_'+treat_name+file_type, dpi=300, bbox_inches='tight')

  plt.figure(figsize=(fig_width, fig_height))
  plot_antenna_angle_vs_speed(df, leader=plot_leader)
  plt.axvline(x=antenna_length, color='green', linestyle='--', label='antenna length')
  plt.savefig('output/antennaangle-dis_'+treat_name+file_type, dpi=300, bbox_inches='tight')
  
  plt.figure(figsize=(fig_width, fig_height))
  plot_antenna_move_vs_dis(df, leader=plot_leader)
  plt.axvline(x=antenna_length, color='green', linestyle='--', label='antenna length')
  plt.savefig('output/antennamove-dis_'+treat_name+file_type, dpi=300, bbox_inches='tight')
  
  plt.figure(figsize=(fig_width, fig_height))
  plot_dis_change_vs_dis(df, leader=plot_leader)
  plt.axvline(x=antenna_length, color='green', linestyle='--', label='antenna length')
  plt.savefig('output/dischange-dis_'+treat_name+file_type, dpi=300, bbox_inches='tight')
  
  plt.figure(figsize=(fig_width, fig_height))
  plot_antennabodydis_vs_dis(df, leader=plot_leader)
  plt.axvline(x=antenna_length, color='green', linestyle='--', label='antenna length')
  plt.savefig('output/AntennaBodyDis-dis_'+treat_name+ '_' + plot_leader + file_type, dpi=300, bbox_inches='tight')

  plt.figure(figsize=(fig_width, fig_height))
  plot_antennatipdis_vs_dis(df, leader=plot_leader)
  plt.savefig('output/AntennaTipDis-dis_'+treat_name+ '_' + plot_leader + file_type, dpi=300, bbox_inches='tight')



##
































          
          
          
  """
  for ind_i in ind_name:
    df_sub = df[df["sex"] == ind_i]
    if df_sub.shape[0] < 1:
      continue
    plot_head_angle_dist(df_sub)
    plt.savefig('output/head_dist_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
    
    if antenna == "00":
      continue
    
    plot_antenna_angle_dist(df_sub, plot_size=(4,3))
    plt.savefig('output/antenna_dist_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
    
    if (ind_i == "m") & (pairing == "FM"):
      plot_antenna_angle_dist(df_sub[ df_sub["fTip_mHead_dis"] < 2 ], plot_size=(4,3))
      plt.savefig('output/antenna_dist_tandem_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
      plot_antenna_angle_dist(df_sub[ df_sub["fTip_mHead_dis"] > 2 ], plot_size=(4,3))
      plt.savefig('output/antenna_dist_sep_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
  """
  

          


          
            
      # movement speed (body center) vs distance
      def center_speed_dis(): 
        plt.figure()
        for ind_i in ind_name:
          df_sub = df[df["sex"] == ind_i]
          plt.scatter(df_sub["fTip_mHead_dis"], df_sub["center_speed"], s=1)
          #rank_bin_plot(df[df["sex"] == ind_i], 200, "fTip_mHead_dis", "center_speed", "r")
        plt.xlim(0.05, 60)
        #plt.ylim(0, 0.6)
        plt.xscale('log')
        #plt.axhline(y=np.mean(df_f["center_speed"]), color='b', linestyle='--')
        #plt.axhline(y=np.mean(df_m["center_speed"]), color='r', linestyle='--')
        
        #plt.subplot(1, 2, 2)
        #plt.hist(df_f["antenna_move"], bins=100, range=[0,0.6], alpha=0.2, orientation='horizontal')
        #plt.hist(df_m["antenna_move"], bins=100, range=[0,0.6], alpha=0.2, orientation='horizontal')
        #sns.boxplot(data=[df_f["center_speed"], df_m["center_speed"]])
        #plt.ylim(0, 0.6)
        plt.show()

      
      
#------------------------------------------------------------------------------#




















# calculate time development of some parameters
      df_shifted = df["frame"].shift(periods=-1)
      
      dis_temp = np.append(
        np.sqrt( np.diff(df["relative_antennatipr_x"])**2 + np.diff(df["relative_antennatipr_y"])**2 ) +
        np.sqrt( np.diff(df["relative_antennatipl_x"])**2 + np.diff(df["relative_antennatipl_y"])**2 ) , np.nan)
      dis_temp[df_shifted==0] = np.nan
      df.loc[:, "antenna_move"] = dis_temp
      
      dis_temp = np.append(np.sqrt( np.diff(df["center_x"])**2 + np.diff(df["center_y"])**2 ), np.nan)
      dis_temp[df_shifted==0] = np.nan
      df.loc[:, "center_speed"] = dis_temp
      
      dis_temp = np.append(np.nan, np.diff(df.loc[:, "center_speed"]))
      dis_temp[df["frame"]==0] = np.nan
      df.loc[:, "center_acc"] = dis_temp
      
      dis_temp = np.append(np.nan, np.diff(df.loc[:, "fTip_mHead_dis"]))
      dis_temp[df["frame"]==0] = np.nan
      df.loc[:, "dis_change"] = -dis_temp


#------------------------------------------------------------------------------#






def subsample(data, original_fps, desired_fps):
  subsampling_factor = int(round(original_fps / desired_fps))
  subsampled_data = data[::subsampling_factor]
  return(subsampled_data)

df = subsample(df, 60, 1)



df_fm = df[df["treat"]=="FM"]
df_f = df[df["treat"]=="F"]
df_m = df[df["treat"]=="M"]
df_fm_f = df_fm[df_fm["sex"] == "f"]
df_fm_m = df_fm[df_fm["sex"] == "m"]
del df


def rank_bin_plot(df_temp, bin_len, rank_object, sum_object, col):
  df2 = df_temp.sort_values(by=rank_object)
  df2 = df2.reset_index(drop=True)
  result1 = df2.groupby(df2.index // bin_len)[rank_object].mean().reset_index()
  result2 = df2.groupby(df2.index // bin_len)[sum_object].mean().reset_index()
  plt.scatter(result1[rank_object], result2[sum_object], s=1, color=col)

# antenna movement vs distance
def antenna_movement_dis(): 
  plt.figure()
  #plt.subplot(1, 2, 1)
  rank_bin_plot(df_fm_f, 1000, "fTip_mHead_dis", "antenna_move", "r")
  rank_bin_plot(df_fm_m, 1000, "fTip_mHead_dis", "antenna_move", "b")
  plt.xlim(0.05, 55)
  #plt.ylim(0, 0.6)
  plt.xscale('log')
  plt.axhline(y=np.mean(df_f["antenna_move"]), color='b', linestyle='--')
  plt.axhline(y=np.mean(df_m["antenna_move"]), color='r', linestyle='--')
  
  #plt.subplot(1, 2, 2)
  #plt.hist(df_f["antenna_move"], bins=100, range=[0,0.6], alpha=0.2, orientation='horizontal')
  #plt.hist(df_m["antenna_move"], bins=100, range=[0,0.6], alpha=0.2, orientation='horizontal')
  #sns.boxplot(data=[df_f["antenna_move"], df_m["antenna_move"]])
  #plt.ylim(0, 0.6)
  plt.show()

# acceleration (body center) vs distance
def center_speed(): 
  plt.figure()
  plt.subplot(1, 2, 1)
  rank_bin_plot(df_fm_f, 200, "fTip_mHead_dis", "center_acc", col="r")
  rank_bin_plot(df_fm_m, 200, "fTip_mHead_dis", "center_acc", col="b")
  plt.xlim(0.05, 10)
  #plt.ylim(-.05, 0.05)
  plt.xscale('log')
  plt.axhline(y=0, color='k', linestyle='--')

  plt.subplot(1, 2, 2)
  plt.scatter(df_fm_f["fTip_mHead_dis"], df_fm_f["center_acc"], s=1, alpha=.1, color="r")
  plt.scatter(df_fm_m["fTip_mHead_dis"], df_fm_m["center_acc"], s=1, alpha=.1, color="b")
  plt.xlim(0.05, 5)
  plt.show()

# antenna movement vs speed
def antenna_move_speed():
  plt.figure()
  plt.subplot(2, 2, 1)
  rank_bin_plot(df_fm_f[df_fm_f["fTip_mHead_dis"]<2], 100, "center_speed", "antenna_move", "r")
  rank_bin_plot(df_fm_m[df_fm_m["fTip_mHead_dis"]<2], 100, "center_speed", "antenna_move", "b")
  
  plt.subplot(2, 2, 2)
  rank_bin_plot(df_fm_f[(df_fm_f["fTip_mHead_dis"]>2) & (df_fm_f["fTip_mHead_dis"]<5)], 100, "center_speed", "antenna_move", "r")
  rank_bin_plot(df_fm_m[(df_fm_m["fTip_mHead_dis"]>2) & (df_fm_m["fTip_mHead_dis"]<5)], 100, "center_speed", "antenna_move", "b")
  
  plt.subplot(2, 2, 3)
  rank_bin_plot(df_fm_f[df_fm_f["fTip_mHead_dis"]>5], 100, "center_speed", "antenna_move", "r")
  rank_bin_plot(df_fm_m[df_fm_m["fTip_mHead_dis"]>5], 100, "center_speed", "antenna_move", "b")

  plt.subplot(2, 2, 4)
  rank_bin_plot(df_f, 100, "center_speed", "antenna_move", "r")
  rank_bin_plot(df_m, 100, "center_speed", "antenna_move", "b")  
  plt.show()

plt.figure()
rank_bin_plot(df_fm_f, 3000, "fTip_mHead_dis", "dis_change", "r")
rank_bin_plot(df_fm_m, 3000, "fTip_mHead_dis", "dis_change", "b")  
plt.xscale('log')
plt.axhline(y=0, color='k', linestyle='--')
plt.show()






def mean_sd_bins(x, y, num_bins = 80):
  bin_edges = np.linspace(min(x), max(x), num_bins + 1)
  bin_edges[0] -= 0.1
  bin_edges[-1] += 0.1
  data_binned = pd.cut(x, bins=bin_edges, labels=False)
  mean_y_per_bin = y.groupby(data_binned).mean()
  std_y_per_bin = y.groupby(data_binned).std()
  bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
  return bin_centers, mean_y_per_bin, std_y_per_bin

def something_I_want_to_do_with_full_data:
  # example of dynamics
  plt.figure(figsize=(6, 3))
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  plt.plot(antenna_tip_dis[0:100+100])
  plt.plot(df_temp["fTip_mHead_dis"][0:100+100])
  #plt.plot(df_temp["next_sl"][0:1000]*10)
  plt.ylim(0,6)
  plt.xlabel("time (frames)")
  plt.ylabel("R-L antenna tip distance (mm)")
  plt.show()
  plt.savefig('dynamics_0-2000.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('dynamics_0-2000.png', dpi=300, bbox_inches='tight')

  # example of dynamics
  plt.figure(figsize=(6, 3))
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( np.diff(df_temp["antennatipr_x"])**2 +np.diff(df_temp["antennatipr_y"])**2 ) +     np.sqrt( np.diff(df_temp["antennatipl_x"])**2 +np.diff(df_temp["antennatipl_y"])**2 )
  plt.plot(antenna_tip_dis[0:1000+1000])
  plt.plot(df_temp["fTip_mHead_dis"][0:1000+1000])
  #plt.plot(df_temp["next_sl"][0:1000]*10)
  plt.ylim(0,4)
  plt.xlabel("time (frames)")
  plt.ylabel("antenna movement (mm)")
  plt.show()
  plt.savefig('dynamics_0-2000.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('dynamics_0-2000.png', dpi=300, bbox_inches='tight')

  
  offset = 46000
  plt.figure(figsize=(6, 3))
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  plt.plot(antenna_tip_dis[offset:offset+2000])
  plt.plot(df_temp["fTip_mHead_dis"][offset:offset+2000])
  #plt.plot(df_temp["next_sl"][0:1000]*10)
  plt.ylim(0,6)
  plt.xlabel("time (frames)")
  plt.ylabel("antenna movement (mm)")
  plt.show()
  plt.savefig('dynamics_46000-48000.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('dynamics_46000-48000.png', dpi=300, bbox_inches='tight')
  
  plt.figure(figsize=(6, 3))
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.append( np.nan, np.sqrt( np.diff(df_temp["antennatipr_x"])**2 +np.diff(df_temp["antennatipr_y"])**2 ) +     np.sqrt( np.diff(df_temp["antennatipl_x"])**2 +np.diff(df_temp["antennatipl_y"])**2 ))
  df_copy = df_temp.copy()
  df_copy['temp'] = antenna_tip_dis
  plt.plot(df_copy['temp'][offset:offset+2000])
  plt.plot(df_copy["fTip_mHead_dis"][offset:offset+2000])
  #plt.plot(df_temp["next_sl"][0:1000]*10)
  plt.ylim(0,8)
  plt.xlabel("time (frames)")
  plt.ylabel("antenna movement (mm)")
  plt.show()
  plt.savefig('dynamics_0-2000.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('dynamics_0-2000.png', dpi=300, bbox_inches='tight')


  
  # distance between r-l antenna
  plt.figure()
  df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="f")]
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  x = df_temp["fTip_mHead_dis"]
  y = antenna_tip_dis
  plt.scatter(x, y, s=1, alpha=0.2)
  bin_centers, mean_y_per_bin, std_y_per_bin = mean_sd_bins(x, y, 50)
    
  plt.errorbar(bin_centers, mean_y_per_bin, yerr=std_y_per_bin, fmt='o', 
    color='red', ecolor='black', capsize=1, linewidth=0.5, markersize=1)
  plt.xlabel("female abdomen tip - male head distance (mm)")
  plt.ylabel("R-L antenna tip distance (mm)")
  plt.show()
  plt.savefig('distance.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('distance.png', dpi=300, bbox_inches='tight')

  
  # antenna movement
  plt.figure()
  df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="f")]
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  x = df_temp["fTip_mHead_dis"]
  y = antenna_tip_dis
  plt.scatter(x, y, s=1, alpha=0.2)
  bin_centers, mean_y_per_bin, std_y_per_bin = mean_sd_bins(x, y, 50)
    
  plt.errorbar(bin_centers, mean_y_per_bin, yerr=std_y_per_bin, fmt='o', 
    color='red', ecolor='black', capsize=1, linewidth=0.5, markersize=1)
  plt.xlabel("female abdomen tip - male head distance (mm)")
  plt.ylabel("R-L antenna tip distance (mm)")
  plt.show()
 
  
  ## sd
  df_ss =df
  plt.figure()
  df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="f") & (df_ss["fTip_mHead_dis"]<15)]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  x = df_temp["fTip_mHead_dis"]
  y = antenna_tip_dis
  bin_centers, mean_y_per_bin, std_y_per_bin_f = mean_sd_bins(x, y, 50)
  
  df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="m") & (df_ss["fTip_mHead_dis"]<15)]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  x = df_temp["fTip_mHead_dis"]
  y = antenna_tip_dis
  bin_centers, mean_y_per_bin, std_y_per_bin_m = mean_sd_bins(x, y, 50)
  
  plt.arrow(*(np.mean(body_length_all), 1.1), *(0, -0.05), head_width=.5, head_length=0.03, fc='k', ec='k')
  
  plt.arrow(*(np.mean(antenna_length), 0.9), *(0, -0.05), head_width=0.5, head_length=0.03, fc='k', ec='k')
          
          
  plt.plot(bin_centers,std_y_per_bin_m, marker='o')
  plt.plot(bin_centers,std_y_per_bin_f, marker='o')
  
  plt.xlabel("Female tip - male head distance (mm)")
  plt.ylabel("S.D. of right-left antennal tips distance")
  plt.show()
  
  ##
  plt.figure()
  df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="f")]
  df_temp = df[(df["treat"]=="FM") & (df["sex"]=="m")]
  antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
  x = df_temp["fTip_mHead_dis"]
  y = antenna_tip_dis
  plt.scatter(x, y, s=1, alpha=0.2)
  bin_centers, mean_y_per_bin, std_y_per_bin = mean_sd_bins(x, y, 50)
    
  plt.errorbar(bin_centers, mean_y_per_bin, yerr=std_y_per_bin, fmt='o', 
    color='red', ecolor='black', capsize=1, linewidth=0.5, markersize=1)
  plt.xlabel("female abdomen tip - male head distance (mm)")
  plt.ylabel("R-L antenna tip distance (mm)")
  plt.show()
  plt.savefig('distance.pdf', dpi=300, bbox_inches='tight')
  plt.savefig('distance.png', dpi=300, bbox_inches='tight')

  
  
def subsample(data, original_fps, desired_fps):
  subsampling_factor = int(round(original_fps / desired_fps))
  subsampled_data = data[::subsampling_factor]
  return(subsampled_data)

df_ss = subsample(df, 60, 5)


plt.figure()
plt.plot(df_ss["fTip_mHead_dis"])
plt.xlim(0,1000)
plt.show()

dis_temp = df_ss["fTip_mHead_dis"]
dis_diff = np.append(np.nan, np.diff(dis_temp))


plt.figure()
plt.scatter(x=df_ss["fTip_mHead_dis"], y= dis_diff, alpha=0.5, s=.5)
plt.ylim(-2,2)
plt.xlim(0,20)
plt.show()


plt.figure()
plt.scatter(x=df_ss["fTip_mHead_dis"], y= dis_diff<0, alpha=0.1, s=.1)
plt.ylim(-2,2)
plt.xlim(0,20)
plt.show()

plt.figure()
plt.scatter(x=df_ss["fTip_mHead_dis"][0:373126], y=df_ss["fTip_mHead_dis"][1:373127], alpha=0.1, s=.1)
plt.ylim(0,4)
plt.xlim(0,4)
plt.show()

plt.figure()
plt.hist(x=df_ss["fTip_mHead_dis"], bins=100, range=[0,2])
plt.yscale('log')  # Set y-axis scale to log
plt.show()


dis_temp = df_ss["fTip_mHead_dis"]
separation = dis_temp > 1

separation_event = []
count = 0
flag = False
for item in separation:
    if item:
      if flag:
        count += 1
        flag = False
      separation_event.append(count)
    else:
        flag = True
        separation_event.append(0)

sepdis = []
septime = []
for i in range(1,max(separation_event)):
  print(i)
  temp = np.array(dis_temp)[np.array(separation_event) == i]
  sepdis.append(max(temp))
  septime.append(len(temp))

plt.figure()
plt.scatter(x=sepdis, y=septime, alpha=0.5, s=.5)
plt.ylim(0,60)
plt.xlim(0,10)
plt.show()
import seaborn as sns

sns.set(style="whitegrid")
sns.scatterplot(x=sepdis, y=septime, label="Data")
sns.lineplot(x=sepdis, y=sns.loess(x=sepdis, y=septime).fit().predict(x), label="Loess Smooth", color='red')
plt.legend()
plt.show()

reverse_separation = separation[::-1]

reunion_time = []
count = 0
flag = False
for item in reverse_separation:
    if item:
      count += 1
      reunion_time.append(count)
    else:
      count = 0
      reunion_time.append(0)

reunion_time = reunion_time[::-1]


plt.figure()
plt.scatter(x=dis_temp, y=reunion_time, alpha=0.5, s=.5)
plt.ylim(0,60)
plt.xlim(0,10)
plt.show()



df_ss2 = df_ss.copy()
df_ss2['antennar_angle'] = np.arctan2(df_ss["antennatipr_y"] - df_ss["antennabaser_y"],
                                   df_ss["antennatipr_x"] - df_ss["antennabaser_x"])
df_ss2['antennal_angle'] = np.arctan2(df_ss["antennatipl_y"] - df_ss["antennabasel_y"],
                                   df_ss["antennatipl_x"] - df_ss["antennabasel_x"])
sl = np.sqrt( np.diff(df_ss['center_x'])**2 + np.diff(df_ss['center_y'])**2 )
df_ss2['next_sl'] = np.append(np.nan, sl)
df_ss2['prev_sl'] = np.append(sl, np.nan)
df_ss2["sl_change"] = np.append(np.append(np.nan, np.diff(sl)), np.nan)
r_antenna_angle_move = np.diff(df_ss2["antennar_angle"])
l_antenna_angle_move = np.diff(df_ss2["antennal_angle"])
r_antenna_angle_move[r_antenna_angle_move > pi] -= pi*2
r_antenna_angle_move[r_antenna_angle_move < -pi] += pi*2
l_antenna_angle_move[l_antenna_angle_move > pi] -= pi*2
l_antenna_angle_move[l_antenna_angle_move < -pi] += pi*2
df_ss2["antenna_moved_angle"] = np.append(np.nan, abs(r_antenna_angle_move)+abs(l_antenna_angle_move))
df_ss2["antenna_tip_dis"] = np.sqrt( (df_ss["antennatipr_x"]-df_ss["antennatipl_x"])**2 + (df_ss["antennatipr_y"]-df_ss["antennatipl_y"])**2)

df_fm_f = df_ss2[(df_ss2["treat"]=="FM") & (df_ss2["sex"]=="f")]
df_fm_m = df_ss2[(df_ss2["treat"]=="FM") & (df_ss2["sex"]=="m")]


##

def plot_xy(x, y, xrange, yrange):
  plt.figure()
  bin_centers, mean_y_per_bin, std_y_per_bin = mean_sd_bins(x,y,50)
  plt.scatter(x, y, s=1, alpha=0.1)
  plt.errorbar(bin_centers, mean_y_per_bin, yerr=std_y_per_bin, fmt='o', 
      color='red', ecolor='black', capsize=1, linewidth=0.5, markersize=1)
  plt.xlim(xrange[0], xrange[1])
  plt.ylim(yrange[0], yrange[1])
  plt.show()

df_temp = df_fm_m[df_fm_m["fTip_mHead_dis"] < 2]
df_temp = df_fm_f[df_fm_f["fTip_mHead_dis"] < 2]

x,y =  df_temp["fTip_mHead_dis"], df_temp["next_sl"]
plot_xy(x, y, [0,2], [0,0.1])

x,y =  df_temp["fTip_mHead_dis"], df_temp["prev_sl"]
plot_xy(x, y, [0,2], [0,0.1])

x,y =  df_temp["fTip_mHead_dis"], df_temp["sl_change"]
plot_xy(x, y, [0,2], [-0.1,0.1])

x,y =  df_temp["fm_center_dis"], df_temp["sl_change"]
plot_xy(x, y, [0,2], [-0.1,0.1])

x,y =  df_temp["fTip_mHead_dis"], df_temp["antenna_moved_angle"]
plot_xy(x, y, [0,2], [0,3])

df_temp = df_fm_m[df_fm_m["prev_sl"] < 0.07]
df_temp = df_fm_f[df_fm_f["prev_sl"] < 0.07]

x,y =  df_temp["prev_sl"], df_temp["antenna_moved_angle"]
plot_xy(x, y, [0,0.07], [0,3])


df_temp = df_fm_m[df_fm_m["next_sl"] < 0.07]
df_temp = df_fm_f[df_fm_f["next_sl"] < 0.07]

x,y =  df_temp["next_sl"], df_temp["antenna_moved_angle"]
plot_xy(x, y, [0,0.07], [0,3])

plt.figure()
plt.hist(df_fm_m["fTip_mHead_dis"], bins=200, edgecolor='black')  # You can adjust the number of bins as needed
plt.yscale('log')  # Set y-axis scale to log
plt.show()


plt.figure()
plt.hist(df_fm_m["fTip_mHead_dis"], bins=100, edgecolor='black')  # You can adjust the number of bins as needed
plt.yscale('log')  # Set y-axis scale to log

df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="f") & (df_ss["fTip_mHead_dis"]<5)]
antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
x = df_temp["fTip_mHead_dis"]
y = antenna_tip_dis
bin_centers, mean_y_per_bin, std_y_per_bin_f = mean_sd_bins(x, y, 100)

df_temp = df_ss[(df_ss["treat"]=="FM") & (df_ss["sex"]=="m") & (df_ss["fTip_mHead_dis"]<5)]
antenna_tip_dis = np.sqrt( (df_temp["antennatipr_x"]-df_temp["antennatipl_x"])**2 + (df_temp["antennatipr_y"]-df_temp["antennatipl_y"])**2)
x = df_temp["fTip_mHead_dis"]
y = antenna_tip_dis
bin_centers, mean_y_per_bin, std_y_per_bin_m = mean_sd_bins(x, y, 100)

plt.plot(bin_centers, 100**(std_y_per_bin_m*10), marker='o', markersize=2, linewidth=1)
plt.plot(bin_centers, 100**(std_y_per_bin_f*10), marker='o', markersize=2, linewidth=1)
plt.show()
