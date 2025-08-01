# R script to measure antennae length and check ACF
{
  library(data.table)
  library(ggplot2)
  
  species <- c("Ret-spe", "Cop-for")
}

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
  
  # antenna sd
  antenna_sd <- NULL
  for(i_spe in species){
    df_antenna = subset(d_size, species == i_spe & antenna == "20" & experiments == "control")
    antenna_sd = c(antenna_sd, 
                       sd( c(df_antenna$antenna_r_length_male, df_antenna$antenna_l_length_male), na.rm=T))
  }
  names(antenna_sd) = species
  
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# ACF
# -------------------------------------------------------------------------------- #
{
  PDF_height = 2
  PDF_width = 2.5
  acf_plot <- function(vec){
    acf_data <- acf(vec)
    acf_df <- data.frame(
      Lag = acf_data$lag[, 1, 1],
      ACF = acf_data$acf[, 1, 1]
    )
    
    p <- ggplot(acf_df, aes(x = Lag, y = ACF)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
      geom_segment(aes(xend = Lag, yend = 0)) +
      geom_point() +
      theme_classic()
    return(p)
  }
  
  ## Ret. spe.
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    # antennae 
    {
      angle_diff_vec <- c(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
      p <- acf_plot(angle_diff_vec)
      p + labs(title = "Antenna moved angle in Reticulitermes speratus",
           x = "Lag (frame)", y = "Autocorrelation") +
        scale_y_continuous(breaks = c(-.5, 0, .5, 1), limits = c(-.5, 1), 
                           labels =  c("-0.5", "0", "0.5", "1")) + 
        scale_x_continuous(breaks = c(0, 30), limits = c(0,30))
      ggsave("output/ACF_antennae_Ret-spe.pdf", width = PDF_width, height = PDF_height)
    }
    # distance
    {
      p <- acf_plot(diff(df$fTip_mHead_dis))
      p + labs(title = "Distance difference in Reticulitermes speratus",
             x = "Lag (frame)", y = "Autocorrelation") +
        theme_classic() +
        scale_y_continuous(breaks = c(-.5, 0, .5, 1), limits = c(-.5, 1), 
                           labels =  c("-0.5", "0", "0.5", "1")) + 
        scale_x_continuous(breaks = c(0, 30, 60), limits = c(0, 60))
      ggsave("output/ACF_dis_Ret-spe.pdf", width = PDF_width, height = PDF_height)
    }
  }
  
  ## Cop for
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    # antennae 
    {
      angle_diff_vec <- c(c(diff(df$angle_antenna_r), diff(df$angle_antenna_l)))
      p <- acf_plot(angle_diff_vec)
      p + labs(title = "Antenna moved angle in Coptotermes formosanus",
               x = "Lag (frame)", y = "Autocorrelation") +
        scale_y_continuous(breaks = c(-.5, 0, .5, 1), limits = c(-.5, 1), 
                           labels =  c("-0.5", "0", "0.5", "1")) + 
        scale_x_continuous(breaks = c(0, 30), limits = c(0,30))
      ggsave("output/ACF_antennae_Cop-for.pdf", width = PDF_width, height = PDF_height)
    }
    # distance
    {
      p <- acf_plot(diff(df$fTip_mHead_dis))
      p + labs(title = "Distance difference in Coptotermes formosanus",
               x = "Lag (frame)", y = "Autocorrelation") +
        theme_classic() +
        scale_y_continuous(breaks = c(-.5, 0, .5, 1), limits = c(-.5, 1), 
                           labels =  c("-0.5", "0", "0.5", "1")) + 
        scale_x_continuous(breaks = c(0, 30, 60), limits = c(0, 60))
      ggsave("output/ACF_dis_Cop-for.pdf", width = PDF_width, height = PDF_height)
    }
  }
}
# -------------------------------------------------------------------------------- #