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
  
  df_control_sep <- subset(df_tandem, fTip_mHead_dis > 2 & fTip_mHead_dis < 5)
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
  
  df_antenna_sep <- subset(df_tandem_plot, fTip_mHead_dis > 2 & fTip_mHead_dis< 5)
}
# -------------------------------------------------------------------------------- #


# solo antenna_move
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
  result <- na.omit(as.data.frame(as.table(tapply(data[[value]], data[, grouping_vars], mean))))
  if(is.null(result$antenna)){
    result$antenna <- antenna
  }
  result$RL <- RL
  result$treat <- treat
  return(result)
}
df_antenna_move_stat <- do.call(rbind, list(
  calculate_mean(df_antenna_sep, "antenna_l_diff", c("video", "antenna", "sex"), "L", "cut"),
  calculate_mean(df_antenna_sep, "antenna_r_diff", c("video", "antenna", "sex"), "R", "cut")
))
colnames(df_antenna_move_stat)[4] <- "antenna_move"

ggplot(df_antenna_move_stat, aes(y=antenna_move, x = antenna, col=RL))+
  geom_point(position = position_dodge(width = .5))+
  stat_summary(fun = mean, fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)), 
               fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)), 
               geom = "errorbar", width = 0.2,
               position = position_dodge(width = .5)) +
  stat_summary(fun = mean, geom = "point", size = 4,
               position = position_dodge(width = .5)) +
  theme_classic() + 
  facet_grid(.~sex)

library(lme4)
r <- lm(antenna_move ~ antenna, data=subset(df_antenna_move_stat, sex=="M" & RL=="L"))
Anova(r)
summary(r)

r <- lm(antenna_move ~ antenna, data=subset(df_antenna_move_stat, sex=="M" & RL=="R"))
Anova(r)
summary(r)

r <- lmer(antenna_move ~ RL + (1|video), data=subset(df_antenna_move_stat, sex=="M" & antenna=="20"))
Anova(r)
summary(r)

r <- lmer(antenna_move ~ RL + (1|video), data=subset(df_antenna_move_stat, sex=="M" & antenna=="15"))
Anova(r)
summary(r)

calculate_mean <- function(data, value, grouping_vars, RL, treat) {
  result <- na.omit(as.data.frame(as.table(tapply(data[[value]], data[, grouping_vars], mean,na.rm=T))))
  if(is.null(result$sex)){
    result$sex <- treat
  }
  result$RL <- RL
  result$treat <- treat
  return(result)
}
df_antenna_move_stat <- do.call(rbind, list(
  calculate_mean(df_control_sep, "antenna_r_diff", c("video", "sex"), "R", "FM"),
  calculate_mean(df_control_sep, "antenna_l_diff", c("video", "sex"), "L", "FM"),
  calculate_mean(df_F, "antenna_l_diff", c("video"), "L", "F"),
  calculate_mean(df_F, "antenna_r_diff", c("video"), "R", "F"),
  calculate_mean(df_M, "antenna_l_diff", c("video"), "L", "M"),
  calculate_mean(df_M, "antenna_r_diff", c("video"), "R", "M")
))
colnames(df_antenna_move_stat)[3] <- "antenna_move"

ggplot(df_antenna_move_stat, aes(y=antenna_move, x = treat, col=RL))+
  geom_point(position = position_dodge(width = .5))+
  stat_summary(fun = mean, fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)), 
               fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)), 
               geom = "errorbar", width = 0.2,
               position = position_dodge(width = .5)) +
  stat_summary(fun = mean, geom = "point", size = 4,
               position = position_dodge(width = .5)) +
  theme_classic()+
  facet_grid(.~sex)


#############################


ggplot(df_tandem, aes(fill=sex))+
  geom_vline(xintercept = antenna_length) + 
  stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff, col=sex),
               fun = 'mean', 
               geom = 'line') +
  stat_summary(aes(x=fTip_mHead_dis, y = antenna_r_diff),
               fun.data = 'mean_cl_normal',
               geom = 'ribbon', alpha = 0.2) +
  stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff, col=sex),
               fun = 'mean', 
               geom = 'line', linetype = "dashed") +
  stat_summary(aes(x=fTip_mHead_dis, y = antenna_l_diff),
               fun.data = 'mean_cl_normal',
               geom = 'ribbon', alpha = 0.2) +
  stat_summary(data = df_F, aes(x = 5.1, y = antenna_r_diff, col=sex), 
               geom = 'point', fun = "mean")+
  stat_summary(data = df_M, aes(x = 5.1, y = antenna_r_diff, col=sex),
               geom = 'point', fun = "mean")+
  stat_summary(data = df_F, aes(x = 5.2, y = antenna_l_diff, col=sex), 
               geom = 'point', fun = "mean", shape=1)+
  stat_summary(data = df_M, aes(x = 5.2, y = antenna_l_diff, col=sex),
               geom = 'point', fun = "mean", shape=1)+
  coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.2))+
  scale_fill_viridis(discrete = T)+
  scale_color_viridis(discrete = T)+
  theme_classic()

df_sep <- subset(df, fTip_mHead_dis > 5)
ggplot(df_sep, aes(fill=sex)) +
  stat_summary(aes(x = 0, y = antenna_r_diff, col=sex), 
               fun.data="mean_cl_normal", position=position_dodge(width=1))+
  stat_summary(data = df_F, aes(x = 1, y = antenna_r_diff, col=sex), 
               fun.data="mean_cl_normal", position=position_dodge(width=1))+
  stat_summary(data = df_M, aes(x = 1, y = antenna_r_diff, col=sex), 
               fun.data="mean_cl_normal", position=position_dodge(width=1))+
  coord_cartesian(ylim=c(0,0.2))

for(i_spe in species){
  for(i_exp in experiments){
    for(i_ant in antenna){
      f_name <- paste("data_fmt/antenna_angle", 
                      i_spe, i_exp, "FM", i_ant, 
                      "df.feather",  sep="_")
      if(!file.exists(f_name)){
        next;
      }
      
      df <- arrow::read_feather(f_name)
      df_antenna <- subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
      if(i_ant == "20"){
        antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                               mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
      } else {
        antenna_length = mean(df_antenna$antenna_l_length_male, na.rm = T)
      }
      
      name <- paste(i_spe, "FM", i_ant, i_exp, sep="_")
      print(name)
      print(antenna_length)
      
      tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/max(df$frame) > 0.5]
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
      
      ggsave(paste0("output", "/", name, "_antenna_move.png", sep=""), 
             width=3, height=2.5, bg = "transparent")
    }
  }
}


