# R script to output antenna movement and distance relationships

# -------------------------------------------------------------------------------- #
# setting
# -------------------------------------------------------------------------------- #
{
  library(data.table)
  library(arrow)
  library(ggplot2)
  library(viridis)
  library(stringr)
  library(rstatix)
  
  species = c("Cop-for", "Hod-sjo", "Ret-spe")
  experiments = c("control", "antenna")
  antenna = c("00", "10", "15", "20")
  
  analyze_FPS = 30
  
  d_size <- data.frame(fread("data_fmt/df_bl_al.csv", header=T))
}

# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Fig. 1D Ret. spe. control antenna movements
# -------------------------------------------------------------------------------- #
{
  # data read
  df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
  df <- df[df$frame %% (30/analyze_FPS) == 0, ] # downsample into 5 FPS
  df_antenna <- subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
  antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                         mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
  
  # focus on pairs that show tandem runs for more than 50% of the time
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  
  ## obtain antenna moved angle and binning with f-m distance
  df$antenna_r_diff <- c(abs(diff(df$angle_antenna_r)), NA)
  df$antenna_r_diff[which(df$frame==0)-1] = NA
  df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)] <- 
    2*pi - df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)]
  
  df$antenna_l_diff <- c(abs(diff(df$angle_antenna_l)), NA)
  df$antenna_l_diff[which(df$frame==0)-1] = NA
  df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)] <-
    2*pi - df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)]
  
  df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
  df_tandem <- subset(df, fTip_mHead_dis <= 5)
  
  # plot
  linetypes <- c("R" = "solid", "L" = "dashed")
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = antenna_length, col = "dimgray", alpha = .8) + 
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff, col=sex, linetype = "R"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff, col=sex, linetype = "L"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5), ylim=c(0, 0.2))+
    scale_y_continuous(breaks = c(0, .2, .1)) +
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_linetype_manual(values = linetypes)+
    theme_classic() +
    theme(
      legend.margin = margin(0, 0, 0, 0)  ,
      legend.position = c(0.2, 0.85),
      legend.title = element_blank(),
      legend.text = element_text(size=5),
      legend.direction = "vertical",
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.spacing.x = unit(0, "cm"),
      legend.spacing.y = unit(0, "cm"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 6),
      panel.background = element_blank()
    )  +
    xlab("Leader-Follower distance (mm)") +
    ylab("Antenna movement (rad)")
  
  ggsave(paste0("output/antenna_move_Ret-spe_control.pdf", sep=""), 
         width=3, height=2.5, bg = "transparent")
  
  df_tandem$tandem <- df_tandem$fTip_mHead_dis < antenna_length
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# antenna removal experiments
# -------------------------------------------------------------------------------- #
{
  df_tandem_plot <- NULL
  antenna_length_plot <- NULL
  for(i_ant in antenna){
    if(i_ant == "00"){next;}
    
    f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", i_ant, "df.feather",  sep="_")
    
    df <- arrow::read_feather(f_name)
    df <- df[df$frame %% (30/analyze_FPS) == 0, ] # downsample
    
    df_antenna <- subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
    if(i_ant == "20"){
      antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                             mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
    } else {
      antenna_length = mean(df_antenna$antenna_l_length_male, na.rm = T)
    }
    antenna_length_plot <- c(antenna_length_plot, antenna_length)
    
    name <- paste("Ret-spe_FM", i_ant, sep="_")
    print(name)
  
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
    df <- df[df$video %in% tandem_pair,]
    
    ## fTip_mHead
    df$antenna_r_diff <- c(abs(diff(df$angle_antenna_r)), NA)
    df$antenna_r_diff[which(df$frame==0)-1] = NA
    df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)] <- 
      2*pi - df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)]
    
    df$antenna_l_diff <- c(abs(diff(df$angle_antenna_l)), NA)
    df$antenna_l_diff[which(df$frame==0)-1] = NA
    df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)] <-
      2*pi - df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)]
    
    df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
    df_tandem <- subset(df, fTip_mHead_dis <= 5)
    df_tandem$antenna <- i_ant
    
    df_tandem_plot <- rbind(df_tandem_plot, df_tandem)
  }
  
  linetypes <- c("R" = "solid", "L" = "dashed")
  df_tandem_plot$antenna <- factor(df_tandem_plot$antenna, 
                                   levels = c("20", "15", "10"))
  ggplot(df_tandem_plot, aes(fill=sex))+
    geom_vline(xintercept = antenna_length, col = "dimgray", alpha = .8) + 
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff, col=sex, linetype = "R"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff, col=sex, linetype = "L"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.35))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_linetype_manual(values = linetypes)+
    facet_grid(. ~ antenna,
               labeller = labeller(
                 antenna = c("20" = "Control",
                         "15" = "Half cut",
                         "10" = "Full cut"))) +
    theme_classic() +
    theme(
      legend.margin = margin(0, 0, 0, 0)  ,
      legend.position = c(0.2, 0.85),
      legend.title = element_blank(),
      legend.text = element_text(size=5),
      legend.direction = "vertical",
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.spacing.x = unit(0, "cm"),
      legend.spacing.y = unit(0, "cm"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 6),
      panel.background = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 7),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank()   
    )  +
    xlab("Leader-Follower distance (mm)") +
    ylab("Antenna movement (rad)")
  
  ggsave("output/antenna_move_Ret-spe_cut.pdf", 
         width=5, height=2, bg = "transparent")
  
  df_tandem_plot$tandem <- df_tandem_plot$fTip_mHead_dis < antenna_length
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# comparison of antenna movement, after obtaining mean for each individual separately
# -------------------------------------------------------------------------------- #
{
  df_F <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_F_20_df.feather")
  df_F$antenna_r_diff <- c(abs(diff(df_F$angle_antenna_r)), NA)
  df_F$antenna_r_diff[which(df_F$frame==0)-1] = NA
  
  df_F$antenna_l_diff <- c(abs(diff(df_F$angle_antenna_l)), NA)
  df_F$antenna_l_diff[which(df_F$frame==0)-1] = NA
  
  df_M <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_M_20_df.feather")
  df_M$antenna_r_diff <- c(abs(diff(df_M$angle_antenna_r)), NA)
  df_M$antenna_r_diff[which(df_M$frame==0)-1] = NA
  
  df_M$antenna_l_diff <- c(abs(diff(df_M$angle_antenna_l)), NA)
  df_M$antenna_l_diff[which(df_M$frame==0)-1] = NA
  
  # Define a helper function to reduce redundancy
  calculate_mean <- function(data, value, grouping_vars, RL, treat, antenna = "20") {
    result <- na.omit(as.data.frame(as.table(tapply(data[[value]], data[, grouping_vars], mean, na.rm=T))))
    if(is.null(result$antenna)){
      result$antenna <- antenna
    }
    result$RL <- RL
    result$treat <- treat
    return(result)
  }
  
  ## Antenna cut experiments
  df_antenna_move_stat <- do.call(rbind, list(
    calculate_mean(df_tandem_plot, "antenna_l_diff", c("video", "antenna", "sex", "tandem"), "L", "cut"),
    calculate_mean(df_tandem_plot, "antenna_r_diff", c("video", "antenna", "sex", "tandem"), "R", "cut")
  ))
  colnames(df_antenna_move_stat)[colnames(df_antenna_move_stat)=="Freq"] <- "antenna_move"
  
  ggplot(subset(df_antenna_move_stat, sex=="M"), aes(y=antenna_move, x = antenna, col=tandem))+
    geom_point(position = position_dodge(width = .5))+
    stat_summary(fun = mean, fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)), 
                 fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)), 
                 geom = "errorbar", width = 0.2,
                 position = position_dodge(width = .5)) +
    stat_summary(fun = mean, geom = "point", size = 4,
                 position = position_dodge(width = .5)) +
    theme_classic() + 
    facet_grid(.~RL)
  
  df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  library(lme4)
  library(multcomp)
  # comp antenna treat of M, L-antenna, when separated
  r <- lmer(antenna_move ~ antenna + (1|colony), 
          data=subset(df_antenna_move_stat, sex=="M" & RL=="L" & tandem == "FALSE"))
  Anova(r)
  summary(glht(r, linfct = mcp(antenna = "Tukey")))
  
  # comp antenna treat of M, L-antenna, when tandem
  r <- lmer(antenna_move ~ antenna + (1|colony), 
            data=subset(df_antenna_move_stat, sex=="M" & RL=="L" & tandem == "TRUE"))
  Anova(r)
  summary(glht(r, linfct = mcp(antenna = "Tukey")))
  
  # comp R-L in M when tandem
  r <- lmer(antenna_move ~ RL + (1|video/colony), 
            data=subset(df_antenna_move_stat, sex=="M" & antenna=="15"  & tandem == "TRUE"))
  Anova(r)
  summary(r)
  
  ## natural experiments
  calculate_mean <- function(data, value, grouping_vars, RL, treat) {
    result <- na.omit(as.data.frame(as.table(tapply(data[[value]], data[, grouping_vars], mean,na.rm=T))))
    if(is.null(result$sex)){
      result$sex <- treat
    }
    if(is.null(result$tandem)){
      result$tandem <- "solo"
    }
    result$RL <- RL
    result$treat <- treat
    return(result)
  }
  df_antenna_move_stat <- do.call(rbind, list(
    calculate_mean(df_tandem, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
    calculate_mean(df_tandem, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM"),
    calculate_mean(df_F, "antenna_l_diff", c("video"), "L", "F"),
    calculate_mean(df_F, "antenna_r_diff", c("video"), "R", "F"),
    calculate_mean(df_M, "antenna_l_diff", c("video"), "L", "M"),
    calculate_mean(df_M, "antenna_r_diff", c("video"), "R", "M")
  ))
  colnames(df_antenna_move_stat)[4] <- "antenna_move"
  df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  ggplot(df_antenna_move_stat, aes(y=antenna_move, x = tandem, col=RL))+
    geom_point(position = position_dodge(width = .5))+
    stat_summary(fun = mean, fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)), 
                 fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)), 
                 geom = "errorbar", width = 0.2,
                 position = position_dodge(width = .5)) +
    stat_summary(fun = mean, geom = "point", size = 4,
                 position = position_dodge(width = .5)) +
    theme_classic()+
    facet_grid(.~sex)
  
  # comp 
  r <- lmer(antenna_move ~ tandem + (1|video/colony), 
            data=subset(df_antenna_move_stat, sex=="M" & RL == "R" ))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
  
  r <- lmer(antenna_move ~ tandem + (1|video/colony), 
            data=subset(df_antenna_move_stat, sex=="F" & RL == "R" ))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
}

# -------------------------------------------------------------------------------- #
# Cop for
# -------------------------------------------------------------------------------- #
{
  df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
  df_antenna <- subset(d_size, species == "Cop-for")
  antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                         mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
  ## fTip_mHead
  df$antenna_r_diff <- c(abs(diff(df$angle_antenna_r)), NA)
  df$antenna_r_diff[which(df$frame==0)-1] = NA
  df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)] <- 
    2*pi - df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)]
  
  df$antenna_l_diff <- c(abs(diff(df$angle_antenna_l)), NA)
  df$antenna_l_diff[which(df$frame==0)-1] = NA
  df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)] <-
    2*pi - df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)]
  
  df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
  df_tandem <- subset(df, fTip_mHead_dis <= 5)
  
  linetypes <- c("R" = "solid", "L" = "dashed")
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = antenna_length) + 
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff, col=sex, linetype = "R"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff, col=sex, linetype = "L"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.3))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_linetype_manual(values = linetypes)+
    theme_classic() +
    theme(
      legend.margin = margin(0, 0, 0, 0)  ,
      legend.position = c(0.2, 0.85),
      legend.title = element_blank(),
      legend.text = element_text(size=5),
      legend.direction = "vertical",
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.spacing.x = unit(0, "cm"),
      legend.spacing.y = unit(0, "cm"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 6),
      panel.background = element_blank()
    )  +
    xlab("Leader-Follower distance (mm)") +
    ylab("Antenna movement (rad)")
  
  ggsave("output/Cop-for_antenna_move.pdf", width=3, height=2.5, bg = "transparent")
}

# -------------------------------------------------------------------------------- #
# Hod sjo
# -------------------------------------------------------------------------------- #
{
  df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
  df_antenna <- subset(d_size, species == "Hod-sjo")
  m_antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                         mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
  f_antenna_length = mean( mean(df_antenna$antenna_r_length_female, na.rm = T), 
                           mean(df_antenna$antenna_l_length_female, na.rm = T), na.rm=T)
  
  ## fTip_mHead
  df$antenna_r_diff <- c(abs(diff(df$angle_antenna_r)), NA)
  df$antenna_r_diff[which(df$frame==0)-1] = NA
  df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)] <- 
    2*pi - df$antenna_r_diff[df$antenna_r_diff>pi & !is.na(df$antenna_r_diff)]
  
  df$antenna_l_diff <- c(abs(diff(df$angle_antenna_l)), NA)
  df$antenna_l_diff[which(df$frame==0)-1] = NA
  df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)] <-
    2*pi - df$antenna_l_diff[df$antenna_l_diff>pi & !is.na(df$antenna_l_diff)]
  
  df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
  df$mTip_fHead_dis <- round(df$mTip_fHead_dis, 1)
  
  df_tandem <- subset(df, fTip_mHead_dis <= 5 & mTip_fHead_dis > 5)
  linetypes <- c("R" = "solid", "L" = "dashed")
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = m_antenna_length) + 
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff, col=sex, linetype = "R"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff, col=sex, linetype = "L"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.3))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_linetype_manual(values = linetypes)+
    theme_classic() +
    theme(
      legend.margin = margin(0, 0, 0, 0)  ,
      legend.position = c(0.2, 0.85),
      legend.title = element_blank(),
      legend.text = element_text(size=5),
      legend.direction = "vertical",
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.spacing.x = unit(0, "cm"),
      legend.spacing.y = unit(0, "cm"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 6),
      panel.background = element_blank()
    )  +
    xlab("Leader-Follower distance (mm)") +
    ylab("Antenna movement (rad)")
  
  ggsave("output/Hod-sjo_fleader_antenna_move.pdf", width=3, height=2.5, bg = "transparent")
  
  
  df_tandem <- subset(df, fTip_mHead_dis > 5 & mTip_fHead_dis <= 5)
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = f_antenna_length) + 
    stat_summary(aes(x=mTip_fHead_dis, y = antenna_r_diff, col=sex, linetype = "R"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=mTip_fHead_dis, y = antenna_r_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    stat_summary(aes(x=mTip_fHead_dis, y = antenna_l_diff, col=sex, linetype = "L"),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x=mTip_fHead_dis, y = antenna_l_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.3))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"))+
    scale_linetype_manual(values = linetypes)+
    theme_classic() +
    theme(
      legend.margin = margin(0, 0, 0, 0)  ,
      legend.position = c(0.2, 0.85),
      legend.title = element_blank(),
      legend.text = element_text(size=5),
      legend.direction = "vertical",
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.spacing.x = unit(0, "cm"),
      legend.spacing.y = unit(0, "cm"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 6),
      panel.background = element_blank()
    )  +
    xlab("Leader-Follower distance (mm)") +
    ylab("Antenna movement (rad)")
  
  ggsave("output/Hod-sjo_mleader_antenna_move.pdf", width=3, height=2.5, bg = "transparent")
}
