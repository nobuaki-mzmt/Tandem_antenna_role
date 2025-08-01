# R script to output antenna movement and distance relationships

# -------------------------------------------------------------------------------- #
# setting
# -------------------------------------------------------------------------------- #
{
  rm(list=ls())
  
  library(data.table)
  library(arrow)
  library(stringr)
  library(rstatix)
  library(dplyr)
  
  library(ggplot2)
  library(viridis)
  library(patchwork)
  
  library(car)
  library(lme4)
  library(multcomp)
  library(MuMIn)
  
  antenna = c("00", "10", "15", "20")
  
  analyze_FPS = 30
  
  load("data_fmt/df_antenna_length.rda")
  load("data_fmt/df_palp_length.rda")
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Ret. spe. antenna movement plot
# -------------------------------------------------------------------------------- #
{
  # data read
  df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
  df <- df[df$frame %% (30/analyze_FPS) == 0, ]
  
  # focus on pairs that show tandem runs for more than 50% of the time
  videos <- unique(df$video)
  tandem_pair <- videos[tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1,
                               df$video, sum)/(max(df$frame)/(30/analyze_FPS))/2 > 0.5]
  print(paste(length(tandem_pair), "/", length(videos)))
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
# Ret. spe. antenna movement stat
# -------------------------------------------------------------------------------- #
{
  # data loading
  {
    # Define a function to process the datasets
    process_antenna_data <- function(data) {
      data$antenna_r_diff <- c(abs(diff(data$angle_antenna_r)), NA)
      data$antenna_r_diff[which(data$frame == 0) - 1] <- NA
      data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)] <- 
        2 * pi - data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)]
      
      data$antenna_l_diff <- c(abs(diff(data$angle_antenna_l)), NA)
      data$antenna_l_diff[which(data$frame == 0) - 1] <- NA
      data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)] <- 
        2 * pi - data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)]
      
      return(data)
    }
    
    # Process each dataset using the function
    df_F <- read_feather("data_fmt/antenna_angle_Ret-spe_control_F_20_df.feather")
    df_F <- process_antenna_data(df_F)
    
    df_M <- read_feather("data_fmt/antenna_angle_Ret-spe_control_M_20_df.feather")
    df_M <- process_antenna_data(df_M)
    
    df <- read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df <- process_antenna_data(df)
    
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- unique(df$video)[
      tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"], 
             df$video, sum)/(max(df$frame)/(30/analyze_FPS))/2 > 0.5]
    df <- df[df$video %in% tandem_pair,]
    
    
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]
    df$tandem[df$tandem] <- "tandem1"
    df$tandem[df$fTip_mHead_dis < palp_length] <- "tandem2"
    df$tandem[df$tandem == "FALSE"] <- "sep"
    
  }
  
  # summarise data
  {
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
  }
  
  # plot
  {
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
  }
  
  # stat
  {
    df_antenna_move_stat$colony <- factor(df_antenna_move_stat$colony)
    
    df_antenna_move_stat <- df_antenna_move_stat %>%
      group_by(video, sex, RL, tandem, treat, colony) %>%
      summarize(antenna_move = mean(antenna_move), .groups = "drop")
    
    
    # comp sex difference across phases
    r <- lmer(antenna_move ~ sex + (1|colony/video), 
              data = subset(df_antenna_move_stat, tandem == "solo"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    
    r <- lmer(antenna_move ~ sex + (1|colony/video), 
              data = subset(df_antenna_move_stat, tandem == "tandem1"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    
    r <- lmer(antenna_move ~ sex + (1|colony/video), 
              data = subset(df_antenna_move_stat, tandem == "tandem2"))
    Anova(r)
    r.squaredGLMM(r)
    
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ sex + (1|colony/video), 
              data = subset(df_antenna_move_stat, tandem == "sep"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    # comparison wthin sex
    r <- lmer(antenna_move ~ tandem + (1|colony) + (1|colony:video), 
              data = subset(df_antenna_move_stat, sex == "M"))
    Anova(r)
    r.squaredGLMM(r)
    summary(glht(r, linfct = mcp(tandem = "Tukey")))
    
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ tandem + (1|colony) + (1|colony:video), 
              data = subset(df_antenna_move_stat, sex == "F"))
    Anova(r)
    r.squaredGLMM(r)
    summary(glht(r, linfct = mcp(tandem = "Tukey")))
    qqnorm(resid(r))
    qqline(resid(r))
    
  }
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# antenna removal experiments antennae movement plots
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
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]
    
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- 
      unique(df$video)[tapply(df$tandem, df$video, sum)/(max(df$frame)/(30/analyze_FPS))/2 > 0.5]
    print(paste(">0.5 tandem:", length(tandem_pair), "/", length(unique(df$video))))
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
      aspect.ratio = .8,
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
         width=7, height=2, bg = "transparent")
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# antenna removal experiments antennae movement stats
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
    
    df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"] 
    df$antenna <- i_ant
    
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
    
    # focus on pairs that show tandem runs for more than 50% of the time
    tandem_pair <- 
      unique(df$video)[tapply(df$tandem, df$video, sum)/(max(df$frame)/(30/analyze_FPS)) > 0.5]
    print(paste(">0.5 tandem:", length(tandem_pair), "/", length(unique(df$video))))
    df <- df[df$video %in% tandem_pair,]
    df_tandem_plot <- rbind(df_tandem_plot, df)
    
  }
  
  # tandem prop
  {
    # antennae move (L) vs tandem prop
    {
      r <- glmer(cbind(tandem_frame, nontandem_frame) ~ antenna_l_sep * antenna + (1|video),
                 family = "binomial", data = df_sum)
      Anova(r)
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
      
      df_sum <- df_sum[df_sum$antenna != "00",]
      scatter_plotL <- ggplot() +
        geom_hline(yintercept = 0.5, linetype = 2) +
        geom_point(aes(x = antenna_l_sep, y = tandem_prop, col = antenna), data = df_sum) +
        scale_color_viridis(discrete = TRUE, end = 0.8, option = "C", 
                            labels = c("full cut", "half cut", "control")) +
        geom_line(aes(fit_x, fit_y), data = logistic_fitting1, 
                  col = viridis(3, option = "C", end = 0.8)[1]) +
        geom_line(aes(fit_x, fit_y), data = logistic_fitting2,
                  col = viridis(3, option = "C", end = 0.8)[2]) +
        geom_line(aes(fit_x, fit_y), data = logistic_fitting3, 
                  col = viridis(3, option = "C", end = 0.8)[3]) +
        labs(x = "Antenna movement (rad/sec)",
             y = "Proportion of tandem run", 
             title = "") +
        scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
        scale_x_continuous(limits = c(0.075, 0.225), 
                           breaks = c(0.1, 0.2), labels = c("0.1", "0.2"))+
        theme_classic() +
        theme(legend.position = c(0.075, 0.95), 
              legend.title = element_blank())
    }
   
    # antennae move (R) vs tandem prop
    {
      r <- glmer(cbind(tandem_frame, nontandem_frame) ~ antenna_r_sep * antenna + (1|video),
                 family = "binomial", data = df_sum)
      Anova(r)
      
      logistic <- function(x){ 1/(1+exp(-x)) }
      Est <- summary(r)$coefficient[,1]
      fit_x <- seq(min(df_sum[df_sum$antenna=="15",]$antenna_r_sep),
                   max(df_sum[df_sum$antenna=="15",]$antenna_r_sep),length.out=120) 
      fit_y <- logistic(Est[1]+Est[2]*fit_x)
      logistic_fitting1 <- data.frame(fit_x, fit_y)
      fit_x <- seq(min(df_sum[df_sum$antenna=="20",]$antenna_r_sep),
                   max(df_sum[df_sum$antenna=="20",]$antenna_r_sep),length.out=120) 
      fit_y <- logistic(Est[1]+Est[3]+(Est[2]+Est[4])*fit_x)

      df_sum <- df_sum[df_sum$antenna != "00",]
      scatter_plotR <- ggplot() +
        geom_hline(yintercept = 0.5, linetype = 2) +
        geom_point(aes(x = antenna_r_sep, y = tandem_prop, col = antenna), data = df_sum) +
        scale_color_viridis(discrete = TRUE, end = 0.8, option = "C", 
                            labels = c("full cut", "half cut", "control")) +
        geom_line(aes(fit_x, fit_y), data = logistic_fitting1, 
                  col = viridis(3, option = "C", end = 0.8)[2]) +
        geom_line(aes(fit_x, fit_y), data = logistic_fitting2,
                  col = viridis(3, option = "C", end = 0.8)[3]) +
        labs(x = "Antenna movement (rad/sec)",
             y = "Proportion of tandem run", 
             title = "") +
        scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
        scale_x_continuous(limits = c(0.075, 0.225), 
                           breaks = c(0.1, 0.2), labels = c("0.1", "0.2"))+
        theme_classic() +
        theme(legend.position = c(0.075, 0.95), 
              legend.title = element_blank())
    }
    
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
    box_plot + scatter_plotL + scatter_plotR + plot_layout(widths = c(2, 4, 4))
    
    ggsave("output/anntena_contribution_tandem_sep.pdf", width = 7.5, height = 2.4 )
    
  }
  
  ## summary stat
  {
    # data prep
    {
      calculate_mean <- function(data, value, grouping_vars, RL, treat) {
        result <- na.omit(as.data.frame(as.table(
          tapply(data[[value]], data[, grouping_vars], mean, na.rm=T))))
        result$RL <- RL
        result$treat <- treat
        return(result)
      }
      
      process_antenna_data <- function(data) {
        tandem_pair <- unique(data$video)[
          tapply(data$fTip_mHead_dis < antenna_length["Ret-spe"], 
                 data$video, sum)/(max(data$frame)/(30/analyze_FPS))/2 > 0.5]
        data <- data[data$video %in% tandem_pair,]
        
        data$antenna_r_diff <- c(abs(diff(data$angle_antenna_r)), NA)
        data$antenna_r_diff[which(data$frame == 0) - 1] <- NA
        data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)] <- 
          2 * pi - data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)]
        
        data$antenna_l_diff <- c(abs(diff(data$angle_antenna_l)), NA)
        data$antenna_l_diff[which(data$frame == 0) - 1] <- NA
        data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)] <- 
          2 * pi - data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)]
        
        data$tandem <- data$fTip_mHead_dis < antenna_length["Ret-spe"]
        data$tandem[data$tandem] <- "tandem1"
        data$tandem[data$fTip_mHead_dis < palp_length] <- "tandem2"
        data$tandem[data$tandem == "FALSE"] <- "sep"
        
        return(data)
      }
      
      df10 <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_10_df.feather")
      df10 <- process_antenna_data(df10)
      df15 <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_15_df.feather")
      df15 <- process_antenna_data(df15)
      df20 <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_antenna_FM_20_df.feather")
      df20 <- process_antenna_data(df20)
      
      df_antenna_move_stat <- do.call(rbind, list(
        calculate_mean(df10, "antenna_r_diff", c("video", "sex", "tandem"), "R", "full"),
        calculate_mean(df10, "antenna_l_diff", c("video", "sex", "tandem"), "L", "full"),
        calculate_mean(df15, "antenna_r_diff", c("video", "sex", "tandem"), "R", "half"),
        calculate_mean(df15, "antenna_l_diff", c("video", "sex", "tandem"), "L", "half"),
        calculate_mean(df20, "antenna_r_diff", c("video", "sex", "tandem"), "R", "control"),
        calculate_mean(df20, "antenna_l_diff", c("video", "sex", "tandem"), "L", "control")
      ))
      colnames(df_antenna_move_stat)[4] <- "antenna_move"
      df_antenna_move_stat$colony <- 
        sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
    
      df_antenna_move_stat$tandem <- factor(
        df_antenna_move_stat$tandem, 
        levels = c("solo", "tandem1", "tandem2", "sep"))
    }
    
    ggplot(df_antenna_move_stat, aes(y=antenna_move, x = treat, col=RL, fill = RL))+
      geom_boxplot(width = 0.4, outlier.shape = NA, 
                   position = position_dodge(0.8), 
                   alpha = 0.25, col = 1) +  
      geom_point(alpha = 0.4, size = 0.75, 
                 position = position_jitterdodge(0.2), show.legend = FALSE) +
      scale_color_viridis_d(direction = -1, end = 0.95, labels = c("L", "R")) +
      scale_fill_viridis_d(direction = -1, end = 0.95, labels = c("L", "R")) +
      labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL, fill = NULL) +
      theme_classic() + 
      theme(
        legend.position = c(0.5, 0.1),  
        legend.direction = "horizontal",  
        legend.box = "horizontal" 
      ) +
      coord_cartesian(ylim = c(0, 0.225)) +
      scale_y_continuous(breaks = c(0, 0.1, 0.2)) +
      facet_grid(sex~tandem)
    
    # comp antenna, L-antenna, when separated
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "sep" & RL == "L" & sex == "M"))
    Anova(r)
    r.squaredGLMM(r)
    summary(glht(r, linfct = mcp(treat = "Tukey")))
    
    qqnorm(resid(r))
    qqline(resid(r))
    
    # comp antenna, L-antenna, when tandem
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "tandem1" & RL == "L" & sex == "M"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "tandem2" & RL == "L" & sex == "M"))
    Anova(r)
    r.squaredGLMM(r)
    
    qqnorm(resid(r))
    qqline(resid(r))
    
    # comp antenna, R-antenna, when separated
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "sep" & RL == "R" & sex == "M"))
    Anova(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    # comp antenna, R-antenna, when tandem
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "tandem1" & RL == "R" & sex == "M"))
    Anova(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ treat + (1|colony), 
              data=subset(df_antenna_move_stat, tandem == "tandem2" & RL == "R" & sex == "M"))
    Anova(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
  }
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Cop for
# -------------------------------------------------------------------------------- #
{
  # data load
  {
    process_antenna_data <- function(data) {
      data$antenna_r_diff <- c(abs(diff(data$angle_antenna_r)), NA)
      data$antenna_r_diff[which(data$frame == 0) - 1] <- NA
      data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)] <- 
        2 * pi - data$antenna_r_diff[data$antenna_r_diff > pi & !is.na(data$antenna_r_diff)]
      
      data$antenna_l_diff <- c(abs(diff(data$angle_antenna_l)), NA)
      data$antenna_l_diff[which(data$frame == 0) - 1] <- NA
      data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)] <- 
        2 * pi - data$antenna_l_diff[data$antenna_l_diff > pi & !is.na(data$antenna_l_diff)]
      
      return(data)
    }
    
    y_range <- 0.25
    
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    df <- process_antenna_data(df)
    df$tandem<- df$fTip_mHead_dis < antenna_length["Cop-for"]
    df$tandem[df$tandem] <- "tandem1"
    df$tandem[df$fTip_mHead_dis < palp_length] <- "tandem2"
    df$tandem[df$tandem == "FALSE"] <- "sep"
    
    df_F <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_F_20_df.feather")
    df_F <- process_antenna_data(df_F)
    
    df_M <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_M_20_df.feather")
    df_M <- process_antenna_data(df_M)
    
    
  }
  
  ## fTip_mHead
  {
    df <- process_antenna_data(df)
    df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
    df_tandem <- subset(df, fTip_mHead_dis <= 5)
    
    linetypes <- c("R" = "solid", "L" = "dashed")
    ggplot(df_tandem, aes(fill=sex))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) + 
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
  }
  
  ## data summarize
  {
    calculate_mean <- function(data, value, grouping_vars, RL, treat) {
      result <- na.omit(as.data.frame(as.table(tapply(data[[value]], 
                                                      data[, grouping_vars], mean,na.rm=T))))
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
    df_antenna_move_stat$colony <- 
      sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_antenna_move_stat$video)
    
    df_antenna_move_stat$tandem <- factor(df_antenna_move_stat$tandem, 
                                          levels = c("solo", "tandem1", "tandem2", "sep"))
  }
  
  # plot
  {
    ggplot(df_antenna_move_stat, aes(x = tandem, y = antenna_move, color = sex, fill = sex)) +
      geom_boxplot(width = 0.4, outlier.shape = NA,
                   position = position_dodge(0.8), alpha=.25, col= 1) +
      geom_point(alpha = 0.4, size = .75, position = position_jitterdodge(0.2),
                 , show.legend = FALSE) +
      scale_color_viridis_d(direction = -1, labels = c("Female", "Male"), 
                            end = 0.95) + 
      scale_fill_viridis_d(direction = -1, 
                           labels = c("Female", "Male"), end = 0.95) +
      labs(x = "", y = "Antenna Movement (rad/sec)", color = NULL) +
      theme_classic() +  # Classic theme
      theme(
        legend.position = c(0.5, 0.9),  # Position legend at the top center
        legend.direction = "horizontal",  # Make the legend horizontal
        legend.box = "horizontal",
        legend.title = element_blank(),
        legend.text = element_text(size=5)
      ) +
      coord_cartesian(ylim = c(0, 0.2)) +
      scale_y_continuous(breaks = c(0, 0.1, 0.2))
    
    ggsave("output/Cop-for_antennastat.pdf", width = 3, height = 3)
  }
  
  # stat
  {
    # comp sex difference across phases
    r <- lmer(antenna_move ~ sex + (1|video), 
              data = subset(df_antenna_move_stat, tandem == "solo"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ sex + (1|video), 
              data = subset(df_antenna_move_stat, tandem == "tandem1"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ sex + (1|video), 
              data = subset(df_antenna_move_stat, tandem == "tandem2"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ sex + (1|video), 
              data = subset(df_antenna_move_stat, tandem == "sep"))
    Anova(r)
    r.squaredGLMM(r)
    qqnorm(resid(r))
    qqline(resid(r))
    
    
    # comparison wthin sex
    r <- lmer(antenna_move ~ tandem + (1|video), 
              data = subset(df_antenna_move_stat, sex == "M"))
    Anova(r)
    r.squaredGLMM(r)
    summary(glht(r, linfct = mcp(tandem = "Tukey")))
    qqnorm(resid(r))
    qqline(resid(r))
    
    r <- lmer(antenna_move ~ tandem + (1|video), 
              data = subset(df_antenna_move_stat, sex == "F"))
    Anova(r)
    r.squaredGLMM(r)
    summary(glht(r, linfct = mcp(tandem = "Tukey")))
    qqnorm(resid(r))
    qqline(resid(r))
    
  }
  
}
# -------------------------------------------------------------------------------- #

