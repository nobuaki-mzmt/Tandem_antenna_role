# R script to output 2D density plot for anntenna distribution

# setting
{
  library(arrow)
  library(ggplot2)
  library(viridis)
  library(stringr)
  species = c("Cop-for", "Hod-sjo", "Ret-spe")
  experiments = c("control", "antenna")
  treatments = c("F", "M", "FM")
  antenna = c("00", "10", "15", "20")
  
  antenna_length <- c(2.253891, 3.65277, 1.842936)
  plot_range <- c(4,6,3)
  names(antenna_length) = names(plot_range) <- species
}

# function for all output
plot_2D_density <- function(df, both_ant, f_name, i_sex, context, i_spe){
  p <- ggplot(df)+
    stat_density_2d(aes(x=relative_antennatipl_x, 
                        y=relative_antennatipl_y,
                        fill = stat(level)), 
                    geom="polygon")
  if(both_ant){
    p <- p + stat_density_2d(aes(x=relative_antennatipr_x,
                                 y=relative_antennatipr_y,
                                 fill = stat(level)), 
                             geom="polygon")
  }
  p <- p + 
    scale_x_continuous(expand = c(0, 0.05), limits = c(-plot_range[i_spe], plot_range[i_spe])) +
    scale_y_continuous(expand = c(0, 0.05), limits = c(-0, plot_range[i_spe])) +
    theme_bw() +
    coord_fixed() +
    scale_fill_viridis()+
    ggtitle(paste0(str_remove(str_remove(str_split(f_name, "/")[[1]][2], "2D_hist_"),  "_df.feather"), i_sex, "_", context)) +
    xlab("x (mm)") + 
    ylab("y (mm)") +
    theme(legend.position = c(0.9, 0.9),
          legend.title = element_blank(),
          text = element_text(size = 12),
          legend.direction = "horizontal") 
  p_name <- str_replace(f_name, "data_fmt", "output/2D_antenna_dist")
  p_name <- str_replace(p_name, "df.feather", paste0(i_sex, "_", context, ".png"))
  return(list(p, p_name))
  #print(p_name)
  #ggsave(p_name)
}

# for loop to output all plots separately
for(i_spe in species){
  for(i_exp in experiments){
    for(i_tre in treatments){
      for(i_ant in antenna){
        f_name <- paste("data_fmt/2D_hist", i_spe, i_exp, i_tre, i_ant, 
                        "df.feather",  sep="_")
        if(file.exists(f_name)){
          df <- arrow::read_feather(f_name)
          df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
        } else{ next;}
        
        if(i_tre == "FM"){
          for(i_sex in c("F","M")){
            if(i_sex =="M"){
              if(i_ant == "00"){ next; }
              df_temp <- subset(df, dis_2_partner <= antenna_length[i_spe] &  sex==i_sex)
              plot_2D_density(df_temp, (i_ant == "20"), f_name, i_sex, "tandem", i_spe)
              df_temp <- subset(df, dis_2_partner > antenna_length[i_spe] &  sex==i_sex)
              plot_2D_density(df_temp, (i_ant == "20"), f_name, i_sex, "sep", i_spe)
            }
            else{
              df$seq = 1:dim(df)[1]
              df_temp <- df[subset(df, dis_2_partner <= antenna_length[i_spe] & sex== "M")$seq - 26973,]
              plot_2D_density(df_temp, TRUE, f_name, i_sex, "tandem", i_spe)
              df_temp <- df[subset(df, dis_2_partner > antenna_length[i_spe] & sex== "M")$seq - 26973,]
              plot_2D_density(df_temp, TRUE, f_name, i_sex, "sep", i_spe)
            }
          }
        } else {
          plot_2D_density(df, TRUE, f_name, i_tre, "solo", i_spe)
        }
      }
    }
  }
}


# figure 1
{
  f_name <- paste("data_fmt/2D_hist", "Ret-spe", "control", "FM", "20", "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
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
               side = "R")
  )
  
  # so many data points 4045950
  # reduce it
  df_plot_subset <- df_plot[seq(1, nrow(df_plot), by = 1), ]
  
  ggplot(df_plot_subset, aes(x=relative_antennatip_x, y=relative_antennatip_y))+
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
}


