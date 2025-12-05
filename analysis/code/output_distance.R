# R script to analyze dynamics between leader-follower distance and tandem running behavior
{
  rm(list = ls())
  
  library(ggplot2)
  library(grid)
  library(viridis)
  library(survival)
  library(survminer)
  library(stringr)
  
  library(coxme)
  library(multcomp)
  library(car)
  library(lme4)
  library(MuMIn)
  
  load("data_fmt/df_antenna_length.rda")
  load("data_fmt/df_palp_length.rda")
}

# -------------------------------------------------------------------------------- #
# function to plot distance change
# -------------------------------------------------------------------------------- #
dis_change_plot <- function(df, species, yrange = 0.1, xrange = 5, reverse = F, lag = 1){
  print(paste(species, length(unique(df$video)), "pairs detected"))
  
  df <- subset(df, sex == "M")
  #df <- df[df$frame %% (30/fps) == 0, ]
  
  if(reverse){
    df$fTip_mHead_dis <- df$mTip_fHead_dis
  }
  
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length[species],
                                         df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  print(paste(length(unique(df$video)), "pairs showed > 0.5 tandem runs"))
  floor_frame <- min(tapply(df$frame, df$video, max))
  print(paste("minimum frame length:", floor_frame))
  df <- df[df$frame < floor_frame, ]
  
  ## fTip_mHead
  df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis, lag = 30), rep(NA, 30))
  df$fTip_mHead_dis_diff[df$frame > floor_frame - 30] <- NA
  
  df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
  df <- subset(df, fTip_mHead_dis <= xrange)
  df$approch <- (df$fTip_mHead_dis_diff < 0)*1
  
  if(F){ # this is for distance change
    p1 <- ggplot(df)+
      geom_hline(yintercept = 0, linetype = 2, linewidth = 1, alpha = .6) + 
      geom_vline(xintercept = antenna_length[species]) + 
      stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                   fun = 'mean', geom = 'line') +
      stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                   fun = 'mean', geom = 'point') +
      stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                   fun.data = 'mean_cl_normal', geom = 'ribbon', alpha = 0.2) +
      theme_classic()+
      coord_cartesian(xlim=c(0, xrange), ylim=c(-yrange, yrange)) +
      scale_y_continuous(breaks = c(-yrange, 0, yrange)) +
      xlab("Leader-follower distance (mm)")+
      ylab("Distance change (mm)")+
      theme(axis.title = element_text(size = 9),
            axis.text = element_text(size = 7),
            aspect.ratio = 1/1.6180339887,
            panel.background = element_blank()
      ) 
  }
  
  p1 <- ggplot(df)+
    geom_hline(yintercept = .5, linetype = 2, linewidth = 1, alpha = .6) + 
    geom_vline(xintercept = antenna_length[species]) + 
    geom_vline(xintercept = palp_length[species]) + 
    stat_summary(aes(x = fTip_mHead_dis, y = approch),
                 fun = 'mean', geom = 'line') +
    stat_summary(aes(x = fTip_mHead_dis, y = approch),
                 fun = 'mean', geom = 'point') +
    stat_summary(aes(x = fTip_mHead_dis, y = approch),
                 fun.data = 'mean_cl_normal', geom = 'ribbon', alpha = 0.2) +
    theme_classic()+
    coord_cartesian(xlim=c(0, xrange), ylim=c(0, 1)) +
    scale_y_continuous(breaks = c(0, 0, 1)) +
    xlab("Leader-follower distance (mm)")+
    ylab("Probability to approach")+
    theme(axis.title = element_text(size = 9),
          axis.text = element_text(size = 7),
          aspect.ratio = 1/1.6180339887,
          panel.background = element_blank()
    ) 
  p2 <- ggplot(df, aes(x=fTip_mHead_dis))+
    geom_histogram(binwidth = 0.1, fill = "#333333", color="black")+
    geom_vline(xintercept = antenna_length[species]) + 
    geom_vline(xintercept = palp_length[species]) + 
    ylab("Count")+
    theme_classic()+
    #scale_y_log10()+
    coord_cartesian(xlim=c(0, xrange)) +
    #scale_y_continuous(labels = scales::label_comma()) +
    theme(axis.text = element_text(size = 7),
          axis.title = element_blank(),
          axis.text.x = element_blank(),
          aspect.ratio = 1/5,
          panel.background = element_blank()
    )
  g1 <- ggplotGrob(p1)
  g2 <- ggplotGrob(p2)
  g <- rbind(g2, g1, size = "first")
  g$widths <- unit.pmax(g1$widths, g2$widths)
  return(list(g, df))
  #return(g)
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Plot all of them
# -------------------------------------------------------------------------------- #
{
  ## Ret spe control
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    g <- dis_change_plot(df, "Ret-spe")
    grid.newpage()
    grid.draw(g[[1]])
    ggsave("output/dis_change_Ret-spe.pdf", g[[1]], width=3, height=4, bg = "transparent")
    
    
    quantile(df[df$fTip_mHead_dis < antenna_length["Ret-spe"],]$fTip_mHead_dis)
    median(df[df$fTip_mHead_dis < antenna_length["Ret-spe"],]$fTip_mHead_dis)
    #df_temp <- subset(df_stat, fTip_mHead_dis == 3.7)
    #r <- glmer(approch ~ 1 + (1|video), family = "binomial", data=df_temp)
    #res <- summary(r)
    #res$coefficients
  }

  # antenna removal experiments
  for(i_ant in c("00", "10", "15", "20")){
    f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", i_ant, "df.feather",  sep="_")
    df <- arrow::read_feather(f_name)
    if(i_ant == "00"){
      g <- dis_change_plot(df, "Ret-spe", reverse = T)
    } else {
      g <- dis_change_plot(df, "Ret-spe")
    }
    grid.newpage()
    grid.draw(g[[1]])
    ggsave(paste0("output/dis_change_Ret-spe_antenna_", i_ant, ".pdf"),
           g[[1]], width=3, height=4, bg = "transparent")
  }
  
  # Cop for
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    g <- dis_change_plot(df, "Cop-for", yrange = .2, xrange = 7)
    grid.newpage()
    grid.draw(g[[1]])
    ggsave(paste0("output/dis_change_Cop-for.pdf"),
           g[[1]], width=3, height=4, bg = "transparent")
    
    quantile(df[df$fTip_mHead_dis < antenna_length["Cop-for"],]$fTip_mHead_dis)
    median(df[df$fTip_mHead_dis < antenna_length["Cop-for"],]$fTip_mHead_dis)
  }
  
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# tandem processing
# -------------------------------------------------------------------------------- #
{
  # data prep
  {
    tandem_process <- function(df, species, experiments, antenna, reverse = F, fps = 5){
      df <- subset(df, sex == "M")
      df <- df[df$frame %% (30/fps) == 0, ] # down sample into 5 FPS
      if(reverse){
        df$tandem <- df$mTip_fHead_dis < antenna_length[species]*1.1
      } else {
        df$tandem <- df$fTip_mHead_dis < antenna_length[species]*1.1
      }
      
      df_sum_temp <- data.frame(
        video = unique(df$video),
        species, experiments, antenna, reverse,
        tandem_prop = tapply(df$tandem, df$video, sum)/length(unique(df$frame)),
        m_speed = tapply(df$mspeed, df$video, mean, na.rm=T)
      )
      
      tandem_pair <- unique(df$video)[
        tapply(df$tandem, df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
      df <- df[df$video %in% tandem_pair,]
      
      df_tandem = NULL; df_sep = NULL;
      if(dim(df)[1] > 0){ 
        videos <- unique(df$video)
        for(i_video in videos){
          df_temp <- subset(df, video == i_video)
          tandem = df_temp$tandem
          if(sum(tandem)>0){
            tan.end <- which(tandem)[c(diff(which(tandem))>1,T)]
            tan.sta <- which(tandem)[c(T, diff(which(tandem))>1)]
            tan_duration <- tan.end - tan.sta + 1
            sep_end <- tan.sta[-1]
            sep_sta <- tan.end[-length(tan.end)]
            sep_duration <- sep_end - sep_sta + 1
            
            tan_cens <- rep(1, length(tan_duration))
            tan_cens[tan.sta == 1 | tan.end == max(df_temp$frame)] <- 0
            
            sep_dis <- NULL
            for(i_s in 1:length(sep_sta)){
              sep_dis <- c(sep_dis, max(df_temp[(sep_sta[i_s]):sep_end[i_s], ]$fTip_mHead_dis))
            }

            leader_moved <- NULL
            for(i_s in 1:length(tan.sta)){
              if(reverse){
                leader_moved <- c(leader_moved, sum(df_temp[(tan.sta[i_s]):tan.end[i_s], ]$mspeed))
              } else{
                leader_moved <- c(leader_moved, sum(df_temp[(tan.sta[i_s]):tan.end[i_s], ]$fspeed))
              }
            }
            
            # data summarize  
            df_tandem_temp <- data.frame(
              name =  i_video,
              species,
              experiments,
              antenna,
              reverse,
              tan_duration = tan_duration * 6/30,
              tan_cens,
              leader_moved
            )
            df_tandem <- rbind(df_tandem, df_tandem_temp)
            
            df_sep_temp <- data.frame(
              name =  i_video,
              species,
              experiments,
              antenna,
              reverse,
              sep_duration = sep_duration * 6/30,
              sep_dis
            )
            df_sep <- rbind(df_sep, df_sep_temp)
          }
        }
      }
      
      return(list(df_sum_temp, df_tandem, df_sep))
    }
    
    df_sum = df_tandem = df_sep <- NULL
    
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df_list <- tandem_process(df, "Ret-spe", "control", "20")
    df_sum <- rbind(df_sum, df_list[[1]]); 
    df_tandem <- rbind(df_tandem, df_list[[2]]); 
    df_sep <- rbind(df_sep, df_list[[3]])
    
    df_list <- tandem_process(df, "Ret-spe", "control", "20", reverse = T)
    df_sum <- rbind(df_sum, df_list[[1]]); 
    df_tandem <- rbind(df_tandem, df_list[[2]]); 
    df_sep <- rbind(df_sep, df_list[[3]])
    
    for(i_ant in c("00", "10", "15", "20")){
      f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", 
                      i_ant, "df.feather",  sep="_")
      df <- arrow::read_feather(f_name)
      df_list <- tandem_process(df, "Ret-spe", "antenna", i_ant)
      df_sum <- rbind(df_sum, df_list[[1]]); 
      df_tandem <- rbind(df_tandem, df_list[[2]]); 
      df_sep <- rbind(df_sep, df_list[[3]])
      
      df_list <- tandem_process(df, "Ret-spe", "antenna", i_ant, reverse = T)
      df_sum <- rbind(df_sum, df_list[[1]]); 
      df_tandem <- rbind(df_tandem, df_list[[2]]); 
      df_sep <- rbind(df_sep, df_list[[3]])
    }
    
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    df_list <- tandem_process(df, "Cop-for", "control", "20")
    df_sum <- rbind(df_sum, df_list[[1]]); 
    df_tandem <- rbind(df_tandem, df_list[[2]]); 
    df_sep <- rbind(df_sep, df_list[[3]])
    
    df_list <- tandem_process(df, "Cop-for", "control", "20", reverse = T)
    df_sum <- rbind(df_sum, df_list[[1]]); 
    df_tandem <- rbind(df_tandem, df_list[[2]]); 
    df_sep <- rbind(df_sep, df_list[[3]])
  }
  
  ggplot(subset(df_sum, experiments == "antenna" & !reverse), aes(x = antenna, y = m_speed))+
    geom_point()
  df_sum$colony <- str_split_fixed(df_sum$video, "_", 5)[,4]
  
  # comparison of male movement distance between treatments
  r <- lmer(m_speed ~ antenna + (1|colony), data = subset(df_sum, experiments == "antenna" & !reverse))
  Anova(r)
  summary(glht(r, linfct = mcp(antenna = "Tukey")))
  
  qqnorm(residuals(r))
  qqline(residuals(r))
  
  # tandem stability
  {
    df_temp <- subset(df_tandem, experiments == "antenna" & !reverse)
    g <- ggsurvplot(
      fit      = survfit(Surv(tan_duration, tan_cens) ~ antenna, 
                         type = "kaplan-meier", 
                         data = df_temp),
      conf.int = TRUE,
      xlab     = "Duration (sec)", 
      ylab     = "Probability of tandem run",
      censor   = FALSE,
      palette = viridis(3, direction = -1, option = "C")
    )
    g$plot + 
      scale_y_continuous(breaks = c(0, .5, 1)) +
      theme_classic() + 
      theme(
        legend.position = c(0.75,0.75),
        legend.title = element_blank() )+
      scale_color_viridis(discrete = TRUE, end = 0.8, option = "C",
                          labels = c("full cut", "half cut", "control")) +
      scale_fill_viridis(discrete = TRUE, end = 0.8, option = "C", 
                         labels = c("full cut", "half cut", "control")) +
      coord_cartesian(xlim =c(0,200))
    ggsave("output/tandem_stability_Ret_antenna_fig.pdf", width = 1.8, height = 2.7)  
    
    
    df_temp$antenna <- factor(df_temp$antenna)
    m <- coxme(Surv(tan_duration, tan_cens) ~ antenna + (1|name), data = df_temp)
    Anova(m)
    
    #
    df_temp <- subset(df_sep, experiments == "antenna" & !reverse)
    g <- ggsurvplot(
      fit      = survfit(Surv(sep_duration) ~ antenna, 
                         type = "kaplan-meier", 
                         data = df_temp),
      conf.int = TRUE,
      xlab     = "Duration (sec)", 
      ylab     = "Probability of separation",
      censor   = FALSE,
      palette = viridis(3, direction = -1, option = "C")
    )
    g$plot + 
      scale_y_continuous(breaks = c(0, .5, 1)) +
      theme_classic() + 
      theme(aspect.ratio = 0.75,
            legend.position = c(0.75,0.75),
            legend.title = element_blank() )
    ggsave("output/Separation_Ret_antenna_fig.pdf", width = 4, height = 3)  
    
    df_temp$antenna <- factor(df_temp$antenna)
    m <- coxme(Surv(sep_duration) ~ antenna + (1|name), data = df_temp)
    Anova(m)
    
    #
    df_temp1 <- subset(df_tandem, experiments == "antenna" & antenna == "00" & reverse)
    df_temp2 <- subset(df_tandem, experiments == "antenna" & !reverse)
    
    max(df_temp1$tan_duration)
    max(df_temp1$leader_moved)
    
    tapply(df_temp2$leader_moved, df_temp2$antenna, max)
    tapply(df_temp2$tan_duration, df_temp2$antenna, max)
    
    mean(df_temp1$leader_moved/df_temp1$tan_duration)
    tapply(df_temp2$leader_moved/df_temp2$tan_duration, df_temp2$antenna, mean)
    
    
    df_temp <- rbind(df_temp1, df_temp2)
    max_moved_dis <- tapply(df_temp$leader_moved, df_temp$name, max)
    videos <- names(max_moved_dis)
    df_temp_stat <- data.frame(
      videos, max_moved_dis, 
      treat = str_split_fixed(videos, "_", 5)[,3],
      colony = str_split_fixed(videos, "_", 5)[,4]
    )
    
    r <- lmer(max_moved_dis ~ treat + (1|colony), data = df_temp_stat)
    Anova(r)
    r.squaredGLMM(r)
    
    qqnorm(residuals(r))
    qqline(residuals(r))
    
    
  }
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# focus on each separation events
# -------------------------------------------------------------------------------- #
{
  data_prep <- function(Species, df){
    df <- subset(df, sex == "M")
    tandem_pair <- unique(df$video)[
      tapply(df$fTip_mHead_dis < antenna_length[Species], 
             df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
    df <- df[df$video %in% tandem_pair,]
    floor_frame <- min(tapply(df$frame, df$video, max))
    df <- df[df$frame < floor_frame, ]
    
    ## fTip_mHead
    df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis, lag = 30), rep(NA, 30))
    df$fTip_mHead_dis_diff[df$frame > floor_frame - 30] <- NA
    df$approch <- (df$fTip_mHead_dis_diff < 0)*1
    
    df$tandem <- df$fTip_mHead_dis < antenna_length[Species]
    
    df_sep_sum <- NULL
    df_sep <- NULL
    df_tan <- NULL
    videos <- unique(df$video)
    for(i_v in videos){
      print(paste(which(videos == i_v), length(videos)))
      df_temp <- subset(df, video == i_v)
      tandem <- df_temp$tandem
      
      tan.end <- which(tandem)[c(diff(which(tandem))>1,T)]
      tan.sta <- which(tandem)[c(T, diff(which(tandem))>1)]
      tan_duration <- tan.end - tan.sta + 1
      sep_end <- tan.sta[-1] - 1
      sep_sta <- tan.end[-length(tan.end)] + 1
      sep_duration <- sep_end - sep_sta + 1
      
      for(i in 1:length(sep_sta)){
        df_temp_sep <- df_temp[sep_sta[i]:sep_end[i],]
        max_sep_dis <- max(df_temp_sep$fTip_mHead_dis)
        
        approaching <- c(FALSE, diff(df_temp_sep$fTip_mHead_dis) < 0)
        if(rev(approaching)[1] == 0){
          count = 0
        } else {
          count = rle(rev(approaching))$length[1]
        }
        start_attraction_point <- rev(df_temp_sep$fTip_mHead_dis)[count+1]
        
        df_sep_sum <- rbind(df_sep_sum,
                            data.frame(
                              sep_sta = sep_sta[i],
                              sep_end = sep_end[i],
                              max_sep_dis, start_attraction_point, 
                              total_time = dim(df_temp_sep)[1],
                              cens = sep_end[i] < max(df_temp$frame),
                              video = df_temp_sep[1,]$video, sep_event = i,
                              f_speed = mean(df_temp_sep$fspeed),
                              m_speed = mean(df_temp_sep$mspeed)
                            )
                            
        )
        
        df_temp_sep$separating <- 
          df_temp_sep$frame < df_temp_sep$frame[df_temp_sep$fTip_mHead_dis >= 2.6][1]
        df_sep <- rbind(df_sep,
                        data.frame(
                          df_temp_sep,
                          sep_event = i
                        )
        )
        
        
        
        
      }
      
      df_tan <- rbind(df_tan, data.frame(
        video = i_v,
        tan_duration
      ))
    }
    
    df_sep_sum$log_total_time <- log10(df_sep_sum$total_time/30)
    df_sep_sum$log_max_sep_dis <- log10(df_sep_sum$max_sep_dis)
    df_sep_sum$colony <- 
      sub("^[^_]*_[^_]*_[^_]*_([^_]*).*", "\\1", df_sep_sum$video)
    
    return(list(df, df_sep_sum, df_sep, df_tan))
  }
  segmented_regression_plot <- function(df_sep_sum){
    candidate_breakpoints <- log10(seq(2, 5, 0.01))
    candidate_breakpoints <- candidate_breakpoints[
      candidate_breakpoints > min(df_sep_sum$log_max_sep_dis)]
    results <- data.frame(breakpoint = numeric(), aic = numeric())
    for (bp in candidate_breakpoints) {
      df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= bp, "below", "above")
      model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
      results <- rbind(results, data.frame(breakpoint = bp, aic = AIC(model)))
    }
    best_breakpoint <- results$breakpoint[which.min(results$aic)]
    threshold = 10^best_breakpoint
    
    df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= best_breakpoint, 
                                 "below", "above")
    model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
    r <- summary(model)
    
    model_below <- lmer(log_total_time ~ log_max_sep_dis + (1|video), 
                        data =  subset(df_sep_sum, segment == "below"))
    model_above <- lmer(log_total_time ~ log_max_sep_dis + (1|video),
                        data =  subset(df_sep_sum, segment == "above"))
    r_squared_below <- r.squaredGLMM(model_below)
    r_squared_above <- r.squaredGLMM(model_above)
    Anova(model_below)
    Anova(model_above)
    
    qqnorm(residuals(model_below))
    qqline(residuals(model_below))
    
    qqnorm(residuals(model_above))
    qqline(residuals(model_above))
    
    x1 <- c(best_breakpoint, max(df_sep_sum$log_max_sep_dis))
    y1 <- r$coefficients[1] + r$coefficients[2] * x1
    x2 <- c(min(df_sep_sum$log_max_sep_dis), best_breakpoint)
    y2 <- r$coefficients[1] + r$coefficients[3] + (r$coefficients[2] + r$coefficients[4]) * x2
    
    ggplot(df_sep_sum, aes()) +
      geom_point(aes(x = log_max_sep_dis, y = log_total_time), color = "black", 
                 alpha = .25, cex = .5) +  # Original data points
      theme_minimal() +
      labs(x = "Maximum separation distance (mm)",
           y = "Separated time (sec)",
           title = "")+
      scale_x_continuous(breaks = log10(c(2, threshold, 5, 10, 20, 50)), 
                         labels = c(2, round(threshold,1), 5, 10, 20, 50)) +  
      scale_y_continuous(labels = function(x) 10^x) +
      theme_classic()+
      geom_vline(xintercept = log10(threshold), 
                 color = "red", linetype = "dashed", size = 0.8)+
      annotate("segment", 
               x = x1[1], y = y1[1], xend = x1[2], yend = y1[2], 
               color = "blue", size = 1) +
      annotate("segment", 
               x = x2[1], y = y2[1], xend = x2[2], yend = y2[2], 
               color = "blue", size = 1)
  }
  
  # Ret-spe
  {
    # data prep
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df_list <- data_prep("Ret-spe", df)
    df_sep_sum <- df_list[[2]]
    
    # segmented regression
    segmented_regression_plot(df_sep_sum)
    ggsave("output/separation_time_dis_Ret-spe.pdf", width = 3, height = 3)
    
    # output some numbers
    {
      sum(df_sep_sum$total_time/30 <= 1) / length(df_sep_sum$total_time)
      sum(df_sep_sum$max_sep_dis <= antenna_length["Ret-spe"]*2) / length(df_sep_sum$total_time)
      quantile(df_sep_sum$max_sep_dis, 0.90)
      
      # Calculate MAD-based Z-scores
      distance <- df_sep_sum$max_sep_dis
      mad <- mad(distance)
      median_distance <- median(distance)
      modified_z_scores <- (distance - median_distance) / mad
      
      # Identify outliers
      outliers <- distance[abs(modified_z_scores) > 4]
      min(outliers)
    }
      
    # time development example
    if(F){
      df_temp <- subset(df, video == "Rspe_55_FM_460_1"  & frame > 9800 & frame < 11800)
      ggplot(data = df_temp)+
        geom_point(aes(x = frame/30, y = fTip_mHead_dis))+
        geom_hline(yintercept = antenna_length["Ret-spe"])+
        ylim(c(0.01,25)) +
        scale_color_viridis(discrete = T, option = "A", end = .5) +
        theme_classic()+
        labs(x = "Time (sec)",
             y = "Leader-follower distance (mm)", title = "") +
        theme(legend.position = "none")
      ggsave("output/dis_timedevelop_example.pdf", width = 3, height = 1.5)
    }
  }
  
  # Cop-for
  {
    # data prep
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    df_list <- data_prep("Cop-for", df)
    df_sep_sum <- df_list[[2]]
    
    # segmented regression
    segmented_regression_plot(df_sep_sum)
    ggsave("output/separation_time_dis_Cop-for.pdf", width = 3, height = 3)
    
    # output some numbers
    {
      sum(df_sep_sum$total_time/30 <= 1) / length(df_sep_sum$total_time)
      sum(df_sep_sum$max_sep_dis <= antenna_length["Cop-for"]*2) / length(df_sep_sum$total_time)
      quantile(df_sep_sum$max_sep_dis, 0.90)
      
      # Calculate MAD-based Z-scores
      distance <- df_sep_sum$max_sep_dis
      mad <- mad(distance)
      median_distance <- median(distance)
      modified_z_scores <- (distance - median_distance) / mad
      
      # Identify outliers
      outliers <- distance[abs(modified_z_scores) > 4]
      min(outliers)
    }
  }
  
  # species comparison
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df_list <- data_prep("Ret-spe", df)
    df_tan_rs <- df_list[[4]]
    df_sep_rs <- df_list[[2]]
    
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    df_list <- data_prep("Cop-for", df)
    df_tan_cf <- df_list[[4]]
    df_sep_cf <- df_list[[2]]
    
    df_tan <- rbind(data.frame(df_tan_cf, species = "Cf"),
                    data.frame(df_tan_rs, species = "Rs"))
    
    r<-survfit(Surv((tan_duration)) ~ species, type = "kaplan-meier", data=df_tan)
    ggsurvplot(fit = r, data = df_tan,
               pval = F, pval.method = TRUE,
               risk.table = F, conf.int = FALSE,
               ncensor.plot = FALSE, size = 1, linetype = 1:3,
               xlab="Time (min)", ggtheme = theme_bw()  + theme(aspect.ratio = 0.75))
    
    m <- coxme(Surv(tan_duration) ~ species + (1|video), data = df_tan)
    Anova(m)
    
    df_sep <- rbind(data.frame(df_sep_cf, species = "Cf"),
                    data.frame(df_sep_rs, species = "Rs"))
    
    r<-survfit(Surv((total_time)) ~ species, type = "kaplan-meier", data=df_sep)
    ggsurvplot(fit = r, data = df_sep,
               pval = F, pval.method = TRUE,
               risk.table = F, conf.int = FALSE,
               ncensor.plot = FALSE, size = 1, linetype = 1:3,
               xlab="Time (min)", ggtheme = theme_bw()  + theme(aspect.ratio = 0.75))
    
    m <- coxme(Surv(total_time) ~ species + (1|video), data = df_sep)
    Anova(m)

  }
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# Speed / Acceleration
# -------------------------------------------------------------------------------- #
{
  data_prep <- function(Species, df)  {
    df <- subset(df, sex == "M")
    tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length[Species],
                                           df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
    df <- df[df$video %in% tandem_pair,]
    floor_frame <- min(tapply(df$frame, df$video, max))
    df <- df[df$frame < floor_frame, ]
    
    ## fTip_mHead
    df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis, lag = 30), rep(NA, 30))
    df$fTip_mHead_dis_diff[df$frame > floor_frame - 30] <- NA
    df$approch <- (df$fTip_mHead_dis_diff < 0)*1
    
    df$tandem <- df$fTip_mHead_dis < antenna_length[Species]
    return(df)
  }
  
  # Ret-spe
  {
    # data prep
    df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
    df <- data_prep("Ret-spe", df)
    
    # speed
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      stat_smooth(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2])+
      stat_smooth(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1])+
      coord_cartesian(ylim = c(0, 24))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    ggsave("output/Ret-spe_speed.pdf", width = 3, height = 3)
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_point(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2], alpha = 0.2)+
      #stat_smooth(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1])+
      coord_cartesian(ylim = c(0, 50))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_point(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = fspeed * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = fspeed * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(0, 50))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_point(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1], alpha = 0.05, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = mspeed * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "red", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = mspeed * 30),
        fun = mean,
        geom = "line", color = "red"
      ) +
      coord_cartesian(ylim = c(0, 50))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    
    
    # acc
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_hline(yintercept = 0) +
      stat_smooth(aes(x = fTip_mHead_dis, y = facc*30), col=viridis(2)[2])+
      stat_smooth(aes(x = fTip_mHead_dis, y = macc*30), col=viridis(2)[1])+
      coord_cartesian(ylim = c(-1.5, 1.5))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Acceleration (mm/sec2)", title = "")
    ggsave("output/Ret-spe_acc.pdf", width = 3, height = 3)
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_point(aes(x = fTip_mHead_dis, y = facc*30), col=viridis(2)[2], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = facc * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = facc * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(-20, 20))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
      ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Ret-spe"]) + 
      geom_vline(xintercept = palp_length["Ret-spe"]) +
      geom_point(aes(x = fTip_mHead_dis, y = macc*30), col=viridis(2)[1], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = macc * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = macc * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(-20, 20))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    
    
    
  }
  
  # Cop-for
  {
    # data prep
    df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
    df <- data_prep("Cop-for", df)
    
    # speed
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      stat_smooth(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2])+
      stat_smooth(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1])+
      coord_cartesian(ylim = c(0, 30))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    ggsave("output/Cop-for_speed.pdf", width = 3, height = 3)
    
    # acc
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      geom_hline(yintercept = 0) +
      stat_smooth(aes(x = fTip_mHead_dis, y = facc*30), col=viridis(2)[2])+
      stat_smooth(aes(x = fTip_mHead_dis, y = macc*30), col=viridis(2)[1])+
      coord_cartesian(ylim = c(-3.5, 3.5))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Acceleration (mm/sec2)", title = "")
    ggsave("output/Cop-for_acc.pdf", width = 3, height = 3)
    
    
    # 
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      geom_point(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = fspeed * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = fspeed * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(0, 50))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      geom_point(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1], alpha = 0.05, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = mspeed * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "red", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = mspeed * 30),
        fun = mean,
        geom = "line", color = "red"
      ) +
      coord_cartesian(ylim = c(0, 50))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      geom_point(aes(x = fTip_mHead_dis, y = facc*30), col=viridis(2)[2], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = facc * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = facc * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(-20, 20))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    ggplot(subset(df, fTip_mHead_dis <= 10))+
      geom_vline(xintercept = antenna_length["Cop-for"]) + 
      geom_vline(xintercept = palp_length["Cop-for"]) +
      geom_point(aes(x = fTip_mHead_dis, y = macc*30), col=viridis(2)[1], alpha = 0.2, size = 0.1)+
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = macc * 30),
        fun.data = function(x) {
          m <- mean(x)
          s <- sd(x)
          data.frame(y = m, ymin = m - s, ymax = m + s)
        },
        geom = "ribbon", fill = "black", alpha = 0.2
      ) +
      stat_summary(
        aes(x = round(fTip_mHead_dis, 1), y = macc * 30),
        fun = mean,
        geom = "line", color = "black"
      ) +
      coord_cartesian(ylim = c(-20, 20))+
      theme_classic()+
      labs(x = "Leader-follower distance (mm)",
           y = "Speed (mm/sec)", title = "")
    
    
    
    
  }
}
# -------------------------------------------------------------------------------- #
