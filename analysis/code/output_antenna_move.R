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
  
  library(car)
  library(lme4)
  library(multcomp)
  
  antenna = c("00", "10", "15", "20")
  
  analyze_FPS = 30
  
  load("data_fmt/df_antenna_length.rda")
}

# -------------------------------------------------------------------------------- #



# -------------------------------------------------------------------------------- #
# Ret. spe. natural antenna movement plot
# -------------------------------------------------------------------------------- #
{
  # data read
  df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
  df <- df[df$frame %% (30/analyze_FPS) == 0, ]
  
  # focus on pairs that show tandem runs for more than 50% of the time
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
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
    geom_vline(xintercept = antenna_length["Ret-spe"], col = "dimgray", alpha = .8) + 
    geom_vline(xintercept = 0.465696, col = "dimgray", alpha = .8) + 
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
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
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
  
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Ret. spe. natural antenna movement stat
# -------------------------------------------------------------------------------- #
{
  # data loading
  {
    df_F <- read_feather("data_fmt/antenna_angle_Ret-spe_control_F_20_df.feather")
    df_F$antenna_r_diff <- c(abs(diff(df_F$angle_antenna_r)), NA)
    df_F$antenna_r_diff[which(df_F$frame==0)-1] = NA
    
    df_F$antenna_l_diff <- c(abs(diff(df_F$angle_antenna_l)), NA)
    df_F$antenna_l_diff[which(df_F$frame==0)-1] = NA
    
    df_M <- read_feather("data_fmt/antenna_angle_Ret-spe_control_M_20_df.feather")
    df_M$antenna_r_diff <- c(abs(diff(df_M$angle_antenna_r)), NA)
    df_M$antenna_r_diff[which(df_M$frame==0)-1] = NA
    
    df_M$antenna_l_diff <- c(abs(diff(df_M$angle_antenna_l)), NA)
    df_M$antenna_l_diff[which(df_M$frame==0)-1] = NA
    
    df <- read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df <- df[df$frame %% (30/analyze_FPS) == 0, ]
    
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- unique(df$video)[
      tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"], 
             df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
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
    
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]
    df$tandem[df$tandem] <- "tandem1"
    df$tandem[df$fTip_mHead_dis < palp_length] <- "tandem2"
    df$tandem[df$tandem == "FALSE"] <- "sep"
    
  }
  
  # helper function to calculate mean
  calculate_mean <- function(data, value, grouping_vars, RL, treat) {
    result <- na.omit(as.data.frame(as.table(
      tapply(data[[value]], data[, grouping_vars], mean,na.rm=T))))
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
  
  #
  df_antenna_move_stat <- do.call(rbind, list(
    calculate_mean(df, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
    calculate_mean(df, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM"),
    calculate_mean(df_F, "antenna_l_diff", c("video"), "L", "F"),
    calculate_mean(df_F, "antenna_r_diff", c("video"), "R", "F"),
    calculate_mean(df_M, "antenna_l_diff", c("video"), "L", "M"),
    calculate_mean(df_M, "antenna_r_diff", c("video"), "R", "M")
  ))
  colnames(df_antenna_move_stat)[4] <- "antenna_move"
  df_antenna_move_stat$colony <- 
    sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  df_antenna_move_stat$tandem <- factor(
    df_antenna_move_stat$tandem, 
    levels = c("solo", "tandem1", "tandem2", "sep"))
  
  ggplot(df_antenna_move_stat, 
         aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, 
                 position = position_dodge(0.8), 
                 alpha = 0.25, col = 1) +  
    geom_point(alpha = 0.4, size = 0.75, 
               position = position_jitterdodge(0.2), show.legend = FALSE) +  
    scale_color_viridis_d(direction = -1, end = 0.95, labels = c("Female", "Male")) +
    scale_fill_viridis_d(direction = -1, end = 0.95, labels = c("Female", "Male")) +
    labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL, fill = NULL) +
    theme_classic() + 
    theme(
      legend.position = c(0.5, 0.1),  
      legend.direction = "horizontal",  
      legend.box = "horizontal" 
    ) +
    coord_cartesian(ylim = c(0, 0.2)) +
    scale_y_continuous(breaks = c(0, 0.1, 0.2))
  ggsave("output/Ret-spe_antennastat.pdf", width = 4, height = 3)
  
  # comp sex difference across phases
  r <- lmer(antenna_move ~ sex + RL + (1|colony) + (1|colony:video), 
            data = subset(df_antenna_move_stat, tandem == "solo"))

    r <- lmer(antenna_move ~ tandem + RL + (1|colony/video), data = subset(df_antenna_move_stat, sex == "M"))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
  
  r <- lmer(antenna_move ~ sex + RL + (1|colony/video), 
            data = subset(df_antenna_move_stat, tandem == "solo"))
  Anova(r)
  library(effectsize)
  print(effectsize::effectsize(r))
  
  df_solo <- subset(df_antenna_move_stat, treat == "F" | treat  == "M")
  df_solo <- subset(df_solo, RL  == "L")
  
  df_solo$speed <- c(
    tapply(df_F$fspeed, df_F$video, mean, na.rm=T),
    tapply(df_M$mspeed, df_M$video, mean, na.rm=T)
  )
  
  df_solo$pause <- c(
    tapply(df_F$fspeed < 0.1, df_F$video, mean, na.rm=T),
    tapply(df_M$mspeed < 0.1, df_M$video, mean, na.rm=T)
  )
  
  ggplot(df_solo, aes(x = sex, y= speed)) + 
    geom_boxplot()
  r <- lmer(speed ~ sex + (1|colony), data = df_solo)  
  Anova(r)
  
  ggplot(df_solo, aes(x = sex, y= pause)) + 
    geom_boxplot()
  
  
  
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
# antenna removal experiments antenae movement plots
# -------------------------------------------------------------------------------- #
{
  df_tandem_plot <- NULL
  antenna_length_plot <- NULL
  for(i_ant in c("00", "10", "15", "20")){
    f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", i_ant, "df.feather",  sep="_")
    df <- arrow::read_feather(f_name)
    df <- df[df$frame %% (30/analyze_FPS) == 0, ] # downsample
    
    name <- paste("Ret-spe_FM", i_ant, sep="_")
    print(name)
    
    if(i_ant == "00"){
      df$fTip_mHead_dis <- df$mTip_fHead_dis
    }
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1
    
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- unique(df$video)[tapply(df$tandem, df$video, sum)/(max(df$frame)/(30/analyze_FPS))/2 > 0.5]
    print(tandem_pair)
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
                                   levels = c("20", "15", "10", "00"))
  ggplot(df_tandem_plot, aes(fill=sex))+
    geom_vline(xintercept = antenna_length["Ret-spe"], col = "dimgray", alpha = .8) + 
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
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, 0.325))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_linetype_manual(values = linetypes)+
    facet_grid(. ~ antenna,
               labeller = labeller(
                 antenna = c("20" = "Control",
                         "15" = "Half cut",
                         "10" = "Full cut",
                         "00" = "no antenna"))) +
    theme_classic() +
    theme(
      aspect.ratio = 1,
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
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# antenna removal experiments
# -------------------------------------------------------------------------------- #
{
  df_tandem_plot <- NULL
  antenna_length_plot <- NULL
  df_sum <- NULL

  for(i_ant in c("00", "10", "15", "20")){
    f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", i_ant, "df.feather",  sep="_")
    df <- arrow::read_feather(f_name)
    df <- df[df$frame %% (30/analyze_FPS) == 0, ] # downsample
    df <- subset(df, sex == "M")
    
    name <- paste("Ret-spe_FM", i_ant, sep="_")
    print(name)
    
    #if(i_ant == "00"){
    #  df$fTip_mHead_dis <- df$mTip_fHead_dis
    #}
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]
    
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
    df_tandem <- subset(df, fTip_mHead_dis <= antenna_length["Ret-spe"])
    df_tandem$antenna <- i_ant
    
    df_sep <- subset(df, fTip_mHead_dis > antenna_length["Ret-spe"])
    df_sep$antenna <- i_ant
    
    df_tandem_plot <- rbind(df_tandem_plot, df_tandem)
    
    df_sum <- rbind(df_sum, data.frame(
      video = unique(df$video),
      antenna_l_tan = tapply(df_tandem$antenna_l_diff, df_tandem$video, mean, na.rm=T),
      antenna_r_tan = tapply(df_tandem$antenna_r_diff, df_tandem$video, mean, na.rm=T),
      antenna_l_sep = tapply(df_sep$antenna_l_diff, df_sep$video, mean, na.rm=T),
      antenna_r_sep = tapply(df_sep$antenna_r_diff, df_sep$video, mean, na.rm=T),
      tandem_frame = tapply(df$tandem, df$video, sum),
      nontandem_frame = tapply(!df$tandem, df$video, sum),
      tandem_prop = tapply(df$tandem, df$video, sum)/(max(df$frame)/(30/analyze_FPS)),
            antenna = i_ant
    ))
  }
  
  r <- glmer(cbind(tandem_frame, nontandem_frame) ~ antenna_l_sep * antenna + (1|video),
             family = "binomial", data = df_sum)
  
  logistic <- function(x){ 1/(1+exp(-x)) }
  Est <- summary(r)$coefficient[,1]
  fit_x <- seq(min(df_sum[df_sum$antenna=="10",]$antenna_l_sep),
               max(df_sum[df_sum$antenna=="10",]$antenna_l_sep),length.out=120) 
  fit_y <- logistic(Est[1]+Est[2]*fit_x)
  logistic_fitting1 <- data.frame(fit_x, fit_y)
  fit_x <- seq(min(df_sum[df_sum$antenna=="15",]$antenna_l_sep),
               max(df_sum[df_sum$antenna=="15",]$antenna_l_sep),length.out=120) 
  fit_y <- logistic(Est[1]+Est[3]+(Est[2]+Est[5])*fit_x)
  logistic_fitting2 <- data.frame(fit_x, fit_y)
  fit_x <- seq(min(df_sum[df_sum$antenna=="20",]$antenna_l_sep),
               max(df_sum[df_sum$antenna=="20",]$antenna_l_sep),length.out=120) 
  fit_y <- logistic(Est[1]+Est[4]+(Est[2]+Est[6])*fit_x)
  logistic_fitting3 <- data.frame(fit_x, fit_y)
  
  r <- glmer(cbind(tandem_frame, nontandem_frame) ~ antenna_r_sep * antenna + (1|video),
             family = "binomial", data = df_sum)
  Est <- summary(r)$coefficient[,1]
  fit_x <- seq(min(df_sum[df_sum$antenna=="15",]$antenna_r_sep),
               max(df_sum[df_sum$antenna=="15",]$antenna_r_sep),length.out=120) 
  fit_y <- logistic(Est[1]+Est[2]*fit_x)
  logistic_fitting4 <- data.frame(fit_x, fit_y)
  fit_x <- seq(min(df_sum[df_sum$antenna=="20",]$antenna_r_sep),
               max(df_sum[df_sum$antenna=="20",]$antenna_r_sep),length.out=120) 
  fit_y <- logistic(Est[1]+Est[3]+(Est[2]+Est[4])*fit_x)
  logistic_fitting5 <- data.frame(fit_x, fit_y)

  df_sum <- df_sum[df_sum$antenna != "00",]
  ggplot() +
    geom_hline(yintercept = 0.5, linetype = 2) +
    geom_point(aes(x = antenna_l_sep, y = tandem_prop, col = antenna), data = df_sum) +
    #geom_point(aes(x = antenna_r_sep, y = tandem_prop, col = antenna), shape = 2, data = df_sum) +
    scale_color_viridis(discrete = TRUE, end = 0.8, option = "C", 
                        labels = c("full cut", "half cut", "control")) +
    geom_line(aes(fit_x, fit_y), data = logistic_fitting1, col = viridis(3, option = "C", end = 0.8)[1]) +
    geom_line(aes(fit_x, fit_y), data = logistic_fitting2, col = viridis(3, option = "C", end = 0.8)[2]) +
    geom_line(aes(fit_x, fit_y), data = logistic_fitting3, col = viridis(3, option = "C", end = 0.8)[3]) +
    labs(x = "Antenna movement (rad/sec)",
         y = "Proportion of tandem run", 
         title = "") +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_x_continuous(limits = c(0.075, 0.225), breaks = c(0.1, 0.2), labels = c("0.1", "0.2"))+
    theme_classic() +
    theme(legend.position = c(0.075, 0.95), 
          legend.title = element_blank())
  ggsave("output/anntena_contribution_tandem.pdf", width = 2.5, height = 2 )
  #geom_line(aes(fit_x, fit_y), data=logistic_fitting4, col = viridis(3, option = "C", end = .8)[2], linetype = 2)+
  #geom_line(aes(fit_x, fit_y), data=logistic_fitting5, col = viridis(3, option = "C", end = .8)[3], linetype = 2)
  
  
  library(viridis)
  library(ggplot2)
  library(patchwork)
  
  # Scatter plot
  scatter_plot <- ggplot(df_sum, aes(x = antenna_l_sep, y = tandem_prop, col = antenna)) +
    geom_hline(yintercept = 0.5, linetype = 2) +
    geom_point() +
    geom_line(data = logistic_fitting1, aes(fit_x, fit_y), col = viridis(3, option = "C", end = 0.8)[1]) +
    geom_line(data = logistic_fitting2, aes(fit_x, fit_y), col = viridis(3, option = "C", end = 0.8)[2]) +
    geom_line(data = logistic_fitting3, aes(fit_x, fit_y), col = viridis(3, option = "C", end = 0.8)[3]) +
    scale_color_viridis(discrete = TRUE, end = 0.8, option = "C", 
                        labels = c("full cut", "half cut", "control")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_x_continuous(limits = c(0.075, 0.225), breaks = c(0.1, 0.2), labels = c("0.1", "0.2"))+
    labs(x = "Antenna movement (rad/sec)", y = "", color = "") +
    theme_classic() +
    theme(axis.line.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = "none")
  
  # Box plot
  box_plot <- ggplot(df_sum, 
                     aes(x = factor(antenna, levels = rev(unique(antenna))),
                         y = tandem_prop, fill = antenna)) +
    geom_hline(yintercept = 0.5, linetype = 2) +
    geom_boxplot(alpha = 0.4, width = .4) +
    geom_point(aes(col=antenna)) +
    scale_color_viridis(discrete = TRUE, end = 0.8, option = "C",
                        labels = c("full cut", "half cut", "control")) +
    scale_fill_viridis(discrete = TRUE, end = 0.8, option = "C", 
                       labels = c("full cut", "half cut", "control")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_x_discrete(labels = rev(c("full cut", "half cut", "control"))) + 
    labs(x = "", y = "Proportion of tandem run", fill = "") +
    theme_classic() +
    theme(legend.position = "none")
  
  # Combine plots side-by-side
  box_plot + scatter_plot + plot_layout(widths = c(2, 4))
  
  ggsave("output/anntena_contribution_tandem.pdf", width = 5.4, height = 2.7 )
  
  ggplot()+
    geom_point(aes(x = antenna_l_tan, y = tandem_prop, col = antenna), data = df_sum)+
    geom_point(aes(x = antenna_r_tan,y = tandem_prop, col = antenna), shape = 2, data = df_sum)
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
  
  # data read
  df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
  df <- df[df$frame %% (30/analyze_FPS) == 0, ]
  
  # focus on pairs that show tandem runs for more than 50% of the time
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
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

# data read
df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
df <- df[df$frame %% (30/analyze_FPS) == 0, ]

# focus on pairs that show tandem runs for more than 50% of the time
tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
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

df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]
df$tandem[df$tandem] <- "tandem1"
df$tandem[df$fTip_mHead_dis < palp_length] <- "tandem2"
df$tandem[df$tandem == "FALSE"] <- "sep"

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
  calculate_mean(df, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
  calculate_mean(df, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM"),
  calculate_mean(df_F, "antenna_l_diff", c("video"), "L", "F"),
  calculate_mean(df_F, "antenna_r_diff", c("video"), "R", "F"),
  calculate_mean(df_M, "antenna_l_diff", c("video"), "L", "M"),
  calculate_mean(df_M, "antenna_r_diff", c("video"), "R", "M")
))
colnames(df_antenna_move_stat)[4] <- "antenna_move"
df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)

df_antenna_move_stat$tandem <- factor(df_antenna_move_stat$tandem, levels = c("solo", "tandem1", "tandem2", "sep"))
ggplot(df_antenna_move_stat, aes(y=antenna_move, x = tandem, col = sex))+
  geom_point(position = positionjitter(), alpha = .25)+
  stat_summary(fun = mean, fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)), 
               fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)), 
               geom = "errorbar", width = 0.2,
               position = position_dodge(width = .5)) +
  stat_summary(fun = mean, geom = "point", size = 4,
               position = position_dodge(width = .5)) +
  scale_color_viridis(discrete = T, direction = -1) +
  theme_classic()

ggplot(df_antenna_move_stat, aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
  geom_boxplot(width = 0.4, outlier.shape = NA, position = position_dodge(0.8), alpha=.25, col= 1) +  # Boxplot with dodge
  geom_point(alpha = 0.4, size = .75, position = position_jitterdodge(0.2)) +  # Jitter with dodge
  scale_color_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
  scale_fill_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
  labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL) +  # Axis labels and no legend title
  theme_classic() +  # Classic theme
  theme(
    legend.position = c(0.5, 0.9),  # Position legend at the top center
    legend.direction = "horizontal",  # Make the legend horizontal
    legend.box = "horizontal"  # Ensure legend items are aligned horizontally
  )+
  coord_cartesian(ylim = c(0, 0.20))
ggsave("output/Ret-spe_antennastat.pdf", width = 4, height = 3)

r <- lmer(antenna_move ~ tandem + RL + (1|colony/video), data = subset(df_antenna_move_stat, sex == "M"))
Anova(r)
summary(glht(r, linfct = mcp(tandem = "Tukey")))

r <- lmer(antenna_move ~ sex + RL + (1|colony/video), 
          data = subset(df_antenna_move_stat, tandem == "solo"))
r <- lmer(antenna_move ~ sex + RL + (1|colony) + (1|colony:video), 
          data = subset(df_antenna_move_stat, tandem == "solo"))
Anova(r)
library(effectsize)
print(effectsize::effectsize(r))

df_solo <- subset(df_antenna_move_stat, treat == "F" | treat  == "M")
df_solo <- subset(df_solo, RL  == "L")

df_solo$speed <- c(
  tapply(df_F$fspeed, df_F$video, mean, na.rm=T),
  tapply(df_M$mspeed, df_M$video, mean, na.rm=T)
)

df_solo$pause <- c(
  tapply(df_F$fspeed < 0.1, df_F$video, mean, na.rm=T),
  tapply(df_M$mspeed < 0.1, df_M$video, mean, na.rm=T)
)

ggplot(df_solo, aes(x = sex, y= speed)) + 
  geom_boxplot()
r <- lmer(speed ~ sex + (1|colony), data = df_solo)  
Anova(r)

ggplot(df_solo, aes(x = sex, y= pause)) + 
  geom_boxplot()


# -------------------------------------------------------------------------------- #
# Cop for
# -------------------------------------------------------------------------------- #
{
  y_range <- 0.25
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
  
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
    geom_vline(xintercept = antenna_length["Cop-for"]) + 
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
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, y_range))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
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
  
  r <- lmer(antenna_r_diff ~ fTip_mHead_dis + (1|video), data = subset(df_tandem, sex == "F"))
  Anova(r)
  r <- lmer(antenna_r_diff ~ fTip_mHead_dis + (1|video), data = subset(df_tandem, sex == "M"))
  
  df$tandem<- df$fTip_mHead_dis < antenna_length["Cop-for"]
  df$tandem[df$tandem] <- "tandem1"
  df$tandem[df$fTip_mHead_dis < palp_length] <- "tandem2"
  df$tandem[df$tandem == "FALSE"] <- "sep"
  
  df_F <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_F_20_df.feather")
  df_F$antenna_r_diff <- c(abs(diff(df_F$angle_antenna_r)), NA)
  df_F$antenna_r_diff[which(df_F$frame==0)-1] = NA
  
  df_F$antenna_l_diff <- c(abs(diff(df_F$angle_antenna_l)), NA)
  df_F$antenna_l_diff[which(df_F$frame==0)-1] = NA
  
  df_M <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_M_20_df.feather")
  df_M$antenna_r_diff <- c(abs(diff(df_M$angle_antenna_r)), NA)
  df_M$antenna_r_diff[which(df_M$frame==0)-1] = NA
  
  df_M$antenna_l_diff <- c(abs(diff(df_M$angle_antenna_l)), NA)
  df_M$antenna_l_diff[which(df_M$frame==0)-1] = NA
  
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
    calculate_mean(df, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
    calculate_mean(df, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM"),
    calculate_mean(df_F, "antenna_l_diff", c("video"), "L", "F"),
    calculate_mean(df_F, "antenna_r_diff", c("video"), "R", "F"),
    calculate_mean(df_M, "antenna_l_diff", c("video"), "L", "M"),
    calculate_mean(df_M, "antenna_r_diff", c("video"), "R", "M")
  ))
  colnames(df_antenna_move_stat)[4] <- "antenna_move"
  df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  df_antenna_move_stat$tandem <- factor(df_antenna_move_stat$tandem, levels = c("solo", "tandem1", "tandem2", "sep"))
  ggplot(df_antenna_move_stat, aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, position = position_dodge(0.8), alpha=.25, col= 1) +  # Boxplot with dodge
    geom_point(alpha = 0.4, size = .75, position = position_jitterdodge(0.2)) +  # Jitter with dodge
    scale_color_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    scale_fill_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL) +  # Axis labels and no legend title
    theme_classic() +  # Classic theme
    theme(
      legend.position = c(0.5, 0.9),  # Position legend at the top center
      legend.direction = "horizontal",  # Make the legend horizontal
      legend.box = "horizontal"  # Ensure legend items are aligned horizontally
    )
  ggsave("output/Cop-for_antennastat.pdf", width = 4, height = 3)
  
  r <- lmer(antenna_move ~ tandem + RL + (1|colony/video), data = subset(df_antenna_move_stat, sex == "M"))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
  
}

# -------------------------------------------------------------------------------- #
# Hod sjo
# -------------------------------------------------------------------------------- #
{
  y_range <- 0.2
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
 
  # focus on pairs that show tandem runs for more than 50% of the time
  #tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Hod-sjo"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
  #df <- df[df$video %in% tandem_pair,]
  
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
  
  df_tandem <- subset(df, fTip_mHead_dis <= 5 & mTip_fHead_dis > 5 & m_behind)
  linetypes <- c("R" = "solid", "L" = "dashed")
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = antenna_length[2]) + 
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
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, y_range))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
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
  
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Hod-sjo"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  
  df$tandem <- 0
  df$tandem[df$mTip_fHead_dis > antenna_length["Hod-sjo"] & df$fTip_mHead_dis <= antenna_length["Hod-sjo"] & df$f_behind] <- "f_leader"
  df$tandem[df$mTip_fHead_dis > antenna_length["Hod-sjo"] & df$fTip_mHead_dis <= 0.7 & df$f_behind] <- "f_leader2"
  df$tandem[df$mTip_fHead_dis > antenna_length["Hod-sjo"] & df$fTip_mHead_dis > antenna_length["Hod-sjo"]] <- "sep"
  
  
  df_antenna_move_stat <- do.call(rbind, list(
    calculate_mean(df, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
    calculate_mean(df, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM")
  ))
  colnames(df_antenna_move_stat)[4] <- "antenna_move"
  df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  df_antenna_move_stat <- df_antenna_move_stat[df_antenna_move_stat$tandem != "0",]
  
  df_antenna_move_stat$tandem <- factor(df_antenna_move_stat$tandem, levels = c("m_leader","m_leader2", "f_leader","f_leader2", "sep"))
  ggplot(subset(df_antenna_move_stat, tandem == "f_leader" | tandem == "f_leader2" | tandem == "sep"), 
         aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, position = position_dodge(0.8), alpha=.25, col= 1) +  # Boxplot with dodge
    geom_point(alpha = 0.4, size = .75, position = position_jitterdodge(0.2)) +  # Jitter with dodge
    scale_color_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    scale_fill_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    coord_cartesian(ylim=c(0,0.3))+
    labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL) +  # Axis labels and no legend title
    theme_classic() +  # Classic theme
    theme(
      legend.position = c(0.5, 0.9),  # Position legend at the top center
      legend.direction = "horizontal",  # Make the legend horizontal
      legend.box = "horizontal"  # Ensure legend items are aligned horizontally
    )
  
  r <- lmer(antenna_move ~ tandem + (1|video), data = subset(df_antenna_move_stat, sex == "F"))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
  # focus on pairs that show tandem runs for more than 50% of the time
  #tandem_pair <- unique(df$video)[tapply(df$mTip_fHead_dis < antenna_length["Hod-sjo"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS))/2 > 0.3]
  #df <- df[df$video %in% tandem_pair,]
  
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
  
  
  df_tandem <- subset(df, fTip_mHead_dis > 5 & mTip_fHead_dis <= 5 & f_behind)
  ggplot(df_tandem, aes(fill=sex))+
    geom_vline(xintercept = antenna_length[2]) + 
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
    coord_cartesian(xlim=c(0, 5.2), ylim=c(0, y_range))+
    scale_fill_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
    scale_color_viridis(discrete = T, labels = c("Female", "Male"), direction = -1)+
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
  
  tandem_pair <- unique(df$video)[tapply(df$mTip_fHead_dis < antenna_length["Hod-sjo"]*1.1, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  
  df$tandem <- 0
  df$tandem[df$fTip_mHead_dis > antenna_length["Hod-sjo"] & df$mTip_fHead_dis <= antenna_length["Hod-sjo"] & df$f_behind] <- "m_leader"
  df$tandem[df$fTip_mHead_dis > antenna_length["Hod-sjo"] & df$mTip_fHead_dis <= 0.7 & df$f_behind] <- "m_leader2"
  df$tandem[df$mTip_fHead_dis > antenna_length["Hod-sjo"] & df$fTip_mHead_dis > antenna_length["Hod-sjo"]] <- "sep"
  
  
  df_antenna_move_stat <- do.call(rbind, list(
    calculate_mean(df, "antenna_r_diff", c("video", "sex", "tandem"), "R", "FM"),
    calculate_mean(df, "antenna_l_diff", c("video", "sex", "tandem"), "L", "FM")
  ))
  colnames(df_antenna_move_stat)[4] <- "antenna_move"
  df_antenna_move_stat$colony <- sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
  
  df_antenna_move_stat <- df_antenna_move_stat[df_antenna_move_stat$tandem != "0",]
  
  df_antenna_move_stat$tandem <- factor(df_antenna_move_stat$tandem, levels = c("m_leader","m_leader2", "f_leader","f_leader2", "sep"))
  ggplot(subset(df_antenna_move_stat, tandem == "m_leader" | tandem == "m_leader2" | tandem == "sep"), 
         aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, position = position_dodge(0.8), alpha=.25, col= 1) +  # Boxplot with dodge
    geom_point(alpha = 0.4, size = .75, position = position_jitterdodge(0.2)) +  # Jitter with dodge
    scale_color_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    scale_fill_viridis_d(direction = -1, end = 0.95) +  # Viridis color palette
    coord_cartesian(ylim=c(0,0.3))+
    labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL) +  # Axis labels and no legend title
    theme_classic() +  # Classic theme
    theme(
      legend.position = c(0.5, 0.9),  # Position legend at the top center
      legend.direction = "horizontal",  # Make the legend horizontal
      legend.box = "horizontal"  # Ensure legend items are aligned horizontally
    )
  
  
  r <- lmer(antenna_move ~ tandem + (1|video), data = subset(df_antenna_move_stat, sex == "F"))
  Anova(r)
  summary(glht(r, linfct = mcp(tandem = "Tukey")))
}
