library(data.table)

# -------------------------------------------------------------------------------- #
# obtain antenna length
# -------------------------------------------------------------------------------- #
{
  d_size <- data.frame(fread("data_fmt/df_bl_al.csv", header=T))
  antenna_length <- NULL
  for(i_spe in species){
    df_antenna = subset(d_size, species == i_spe & antenna == "20" & experiments == "control")
    antenna_length = c(antenna_length, 
                       mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                             mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T))
  }
  names(antenna_length) = species
  
  save(antenna_length, file = "data_fmt/df_antenna_length.rda")
  
  palp_length <- c(0.47, 0.62)
  names(palp_length) = species[c(3,1)]
  save(palp_length, file = "data_fmt/df_palp_length.rda")
}
# -------------------------------------------------------------------------------- #

angle_diff_vec <- NULL
df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))

df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_20_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))


df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_15_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))

df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_10_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))

df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))

df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
acf(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
acf(c(diff(df[df$sex == "F",]$fTip_mHead_dis)))
acf(c(diff(df[df$sex == "F",]$mTip_fHead_dis)))
angle_diff_vec <- c(angle_diff_vec, c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))

acf(na.omit(angle_diff_vec))

acf(df$angle_antenna_r,lag.max = 300)

