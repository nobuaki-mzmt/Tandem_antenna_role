# R script to output 2D density plot for anntenna distribution

# -------------------------------------------------------------------------------- #
# setting
# -------------------------------------------------------------------------------- #
{
  library(arrow)
  library(ggplot2)
  library(viridis)
  library(stringr)
  species = c("Cop-for", "Hod-sjo", "Ret-spe")
  experiments = c("control", "antenna")
  treatments = c("F", "M", "FM")

  antenna_length <- c(2.253891, 3.65277, 1.842936)
  palp_length <-0.465696
  plot_range <- c(4,6,3)
  names(antenna_length) = names(plot_range) <- species
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Ret spe (figure 1)
# -------------------------------------------------------------------------------- #
{
  f_name <- paste("data_fmt/2D_hist", "Ret-spe", "control", "FM", "20", "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
  
  # consider fTip_mHead_dis < antenna_length as beting tandem running
  df$context <- df$fTip_mHead_dis <= antenna_length["Ret-spe"]
  df$context[df$context] <- "tandem"
  df$context[df$context == "FALSE"] <- "separation"
  df_plot <- df
  
  f_name <- paste("data_fmt/2D_hist", "Ret-spe", "control", "F", "20", "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df$context <- "solo"
  df_plot <- rbind(df_plot, df)
  
  f_name <- paste("data_fmt/2D_hist", "Ret-spe", "control", "M", "20", "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df$context <- "solo"
  df_plot <- rbind(df_plot, df)
  
  df_plot$context <- factor(df_plot$context, levels = c("solo", "tandem", "separation"))
  df_plot <- df_plot[,c("relative_antennatipr_x", "relative_antennatipr_y",
                        "relative_antennatipl_x",  "relative_antennatipl_y",
                        "sex", "context" )]
  df_plot <- rbind(
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipr_x,
               relative_antennatip_y = df_plot$relative_antennatipr_y,
               side = "R"),
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipl_x,
               relative_antennatip_y = df_plot$relative_antennatipl_y,
               side = "L")
  )
  
  # so many data points 4045950
  # reduce it
  # df_plot_subset <- df_plot[seq(1, nrow(df_plot), by = 100), ]
  
  ggplot(df_plot, aes(x=relative_antennatip_x, y=relative_antennatip_y))+
    stat_density_2d(aes(fill = stat(level)), geom="polygon")+ 
    #geom_bin2d(binwidth = 0.1) +
    #coord_cartesian(xlim=c(-2.5, 2.5), ylim=c(0, 2.5))+
    coord_fixed(xlim=c(-2.5, 2.5), ylim=c(-0.3, 2.5))+
    scale_y_continuous(breaks = c(0, 1, 2)) +
    theme_bw() +
    scale_fill_viridis()+
    xlab("x (mm)") + 
    ylab("y (mm)") +
    facet_grid(context ~ sex,
               switch = "y", 
               labeller = labeller(
                 sex = c("F" = "Female",
                         "M" = "Male"))) +
    theme(axis.title = element_text(size = 8),
          axis.text = element_text(size = 6),
          legend.position = "top",
          legend.title = element_blank(),
          legend.direction = "horizontal",
          legend.key.size = unit(0.2, "cm"),
          legend.text = element_text(size = 5),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.margin = margin(0, 0, -25, 0)  ,
          legend.spacing.y = unit(0.05, "cm"),
          legend.title.align = 0,
          strip.placement = "outside",
          strip.background = element_blank(),
          strip.text = element_text(size = 7),
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank()   
          )  +
    annotate(geom = "point", x = 0.38, y = -0.27, color = 1, size = 0.5, shape = 1) +
    annotate(geom = "point", x = -0.36, y = -0.26, color = 1, size = 0.5, shape = 1) +
    annotate(geom = "point", x = 0, y = 0, color = 2, size = 0.5, shape = 1)
  ggsave("output/2Dantenna_dist_Ret-spe_control.pdf", width = 4, height = 2.6)
  
  
  df_plot <- df_plot %>%
    mutate(angle = atan2(relative_antennatip_y, relative_antennatip_x))  
  
  
  
  data <- (subset(df_plot, sex=="F" & context =="solo" & side =="R")$angle)
  lower_bound <- quantile(data, 0.25) / pi * 180
  upper_bound <- quantile(data, 0.75) / pi * 180
  upper_bound <- mean(data) / pi * 180
  r <- t.test(data)
  r$conf.int * 180 /pi
  
  ggplot
}
# -------------------------------------------------------------------------------- #
{
  f_name <- paste("data_fmt/2D_hist", "Ret-spe", "control", "FM", "20", "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
  df <- df %>%
    mutate(angle = atan2(relative_antennatipl_y, relative_antennatipl_x))  
  #df$angle[df$angle < 0] <- df$angle[df$angle < 0] + 2*pi
  plot(density(subset(df, sex == "F" & fTip_mHead_dis < 1.8)$angle))
  points(density(subset(df, sex == "F" & fTip_mHead_dis > 1.8)$angle))
  ggplot(subset(df, sex == "F" & fTip_mHead_dis < 10))+
    stat_smooth(aes(x = fTip_mHead_dis, y = angle/pi*180))  
}

# -------------------------------------------------------------------------------- #
# Cop for
# -------------------------------------------------------------------------------- #
{
  df <- arrow::read_feather("data_fmt/2D_hist_Cop-for_control_FM_20_df.feather")
  df$context <- df$fTip_mHead_dis <= antenna_length["Cop-for"]
  df$context[df$context] <- "tandem"
  df$context[df$context == "FALSE"] <- "separation"
  df_plot <- df
  
  df_plot <- rbind(
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipr_x,
               relative_antennatip_y = df_plot$relative_antennatipr_y,
               side = "R"),
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipl_x,
               relative_antennatip_y = df_plot$relative_antennatipl_y,
               side = "L")
  )
  df_plot$context <- factor(df_plot$context, levels = c("tandem", "separation"))
  
   
  ggplot(df_plot, aes(x=relative_antennatip_x, y=relative_antennatip_y))+
    stat_density_2d(aes(fill = stat(level)), geom="polygon")+ 
    coord_fixed(xlim=c(-3.5, 3.5), ylim=c(-0.5, 2.5))+
    scale_y_continuous(breaks = c(0, 1, 2)) +
    theme_bw() +
    scale_fill_viridis()+
    xlab("x (mm)") + 
    ylab("y (mm)") +
    facet_grid(context ~ sex,
               switch = "y", 
               labeller = labeller(
                 sex = c("F" = "Female",
                         "M" = "Male"))) +
    theme(axis.title = element_text(size = 8),
          axis.text = element_text(size = 6),
          legend.position = "top",
          legend.title = element_blank(),
          legend.direction = "horizontal",
          legend.key.size = unit(0.2, "cm"),
          legend.text = element_text(size = 5),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.margin = margin(0, 0, -25, 0)  ,
          legend.spacing.y = unit(0.05, "cm"),
          legend.title.align = 0,
          strip.placement = "outside",
          strip.background = element_blank(),
          strip.text = element_text(size = 7),
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank()   
    )  +
    annotate(geom = "point", 
             x = mean(df$relative_antennabaser_x), 
             y = mean(df$relative_antennabaser_y), 
             color = 1, size = 0.5, shape = 1) +
    annotate(geom = "point", 
             x = mean(df$relative_antennabasel_x), 
             y = mean(df$relative_antennabasel_y), 
             color = 1, size = 0.5, shape = 1) +
    annotate(geom = "point", x = 0, y = 0, color = 2, size = 0.5, shape = 1)
  
  ggsave("output/2Dantenna_dist_Cop-for.pdf", width = 4, height = 2.6)
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Hod sjo
# -------------------------------------------------------------------------------- #
{
  df <- arrow::read_feather("data_fmt/2D_hist_Hod-sjo_control_FM_20_df.feather")
  df$context <- "others"
  f_leader <- df$fTip_mHead_dis <= antenna_length["Hod-sjo"] & df$m_behind
  m_leader <- df$mTip_fHead_dis <= antenna_length["Hod-sjo"] & df$f_behind
  df$context[f_leader & !m_leader] <- "tandem_f-m"
  df$context[m_leader & !f_leader] <- "tandem_m-f"
  df$context[!m_leader & !f_leader] <- "separation"
  df_plot <- df
  
  df_plot <- rbind(
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipr_x,
               relative_antennatip_y = df_plot$relative_antennatipr_y,
               side = "R"),
    data.frame(df_plot[,c("sex", "context")],
               relative_antennatip_x = df_plot$relative_antennatipl_x,
               relative_antennatip_y = df_plot$relative_antennatipl_y,
               side = "L")
  )
  df_plot$context <- factor(df_plot$context, levels = c("tandem_m-f", "tandem_f-m", "separation", "others"))
  
  
  plot_hod <- function(plot_type){
    df_plot_temp <- df_plot[df_plot$context == plot_type, ]
    ggplot(df_plot_temp, aes(x=relative_antennatip_x, y=relative_antennatip_y)) +
      stat_density_2d(aes(fill = after_stat(level)), geom="polygon")+ 
      coord_fixed(xlim=c(-8, 8), ylim=c(-2.5, 6))+
      scale_y_continuous(breaks = seq(-2, 6, 2)) +
      scale_x_continuous(breaks = seq(-8, 8, 4)) +
      theme_bw() +
      scale_fill_viridis()+
      xlab("x (mm)") + 
      ylab("y (mm)") +
      facet_grid(. ~ sex,
                 switch = "y", 
                 labeller = labeller(
                   sex = c("F" = "Female",
                           "M" = "Male"))) +
      theme(axis.title = element_text(size = 8),
            axis.text = element_text(size = 6),
            legend.position = "top",
            legend.title = element_blank(),
            legend.direction = "horizontal",
            legend.key.size = unit(0.2, "cm"),
            legend.text = element_text(size = 5),
            legend.background = element_rect(fill = "transparent", color = NA),
            legend.margin = margin(0, 0, -25, 0)  ,
            legend.spacing.y = unit(0.05, "cm"),
            legend.title.align = 0,
            strip.placement = "outside",
            strip.background = element_blank(),
            strip.text = element_text(size = 7),
            panel.grid.major = element_blank(), 
            panel.grid.minor = element_blank()   
      )  +
      annotate(geom = "point", 
               x = mean(df$relative_antennabaser_x), 
               y = mean(df$relative_antennabaser_y), 
               color = 1, size = 0.5, shape = 1) +
      annotate(geom = "point", 
               x = mean(df$relative_antennabasel_x), 
               y = mean(df$relative_antennabasel_y), 
               color = 1, size = 0.5, shape = 1) +
      annotate(geom = "point", x = 0, y = 0, color = 2, size = 0.5, shape = 1)
    #ggsave(paste0("output/2Dantenna_dist_Hod-sjo_", plot_type, ".pdf"), width = 4, height = 2.6)
  }
  plot_hod("tandem_f-m")
  plot_hod("tandem_m-f")
  plot_hod("separation")
}
# -------------------------------------------------------------------------------- #
