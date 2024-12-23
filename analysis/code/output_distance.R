# R script to analyze dynamics between leader-follower distance and tandem running behavior

{
  rm(list = ls())
  
  library(ggplot2)
  library(grid)
  library(viridis)
  library(survival)
  library(survminer)
  
  library(coxme)
  library(multcomp)
  library(car)
  library(lme4)
  
  load("data_fmt/df_antenna_length.rda")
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
  
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length[species]*1.1,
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
    geom_vline(xintercept = 0.465696) + 
    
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
    geom_vline(xintercept = 0.465696) + 
    ylab("Count")+
    theme_classic()+
    scale_y_log10()+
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
  
  g[[2]]
  
  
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
    g <- dis_change_plot(df, "Cop-for", yrange = .2)
    grid.newpage()
    grid.draw(g[[1]])
    ggsave(paste0("output/dis_change_Cop-for.pdf"),
           g[[1]], width=3, height=4, bg = "transparent")
  }
  
  # Hod sjo
  {
    df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
    
    g <- dis_change_plot(df, "Hod-sjo", yrange = .25)
    grid.newpage()
    grid.draw(g[[1]])
    ggsave(paste0("output/dis_change_Hod-sjo_fleader.pdf"),
           g[[1]], width=3, height=4, bg = "transparent")
    
    g <- dis_change_plot(df, "Hod-sjo", yrange = .25, reverse = T)
    grid.newpage()
    grid.draw(g[[1]])
    ggsave(paste0("output/dis_change_Hod-sjo_mleader.pdf"),
           g[[1]], width=3, height=4, bg = "transparent")
  }
  
}
# -------------------------------------------------------------------------------- #

# -------------------------------------------------------------------------------- #
# tandem processing
# -------------------------------------------------------------------------------- #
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
    tandem_prop = tapply(df$tandem, df$video, sum)/length(unique(df$frame))
  )
  
  tandem_pair <- unique(df$video)[tapply(df$tandem, df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  
  df_tandem = NULL; df_sep = NULL;
  if(dim(df)[1] > 0){ 
    videos <- unique(df$video)
    for(i_video in videos){
      df_temp <- subset(df, video == i_video)
      tandem = df_temp$tandem
      tandem.smoothing <- function(vec, min.sec){ 
        if(sum(vec)>0){
          timing <- which(vec)[c(T, diff(which(vec))>1)]
          end    <- which(vec)[c(diff(which(vec))>1,T)]
          for(fi in 1:length(timing)){
            if(length( vec[timing[fi]:end[fi]]) < min.sec ){
              vec[timing[fi]:end[fi]] <- F
            }
          }
        }
        return(vec)
      }
      tandem <- tandem.smoothing(tandem, fps * 2)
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
        
        # data summarize  
        df_tandem_temp <- data.frame(
          name =  i_video,
          species,
          experiments,
          antenna,
          reverse,
          tan_duration = tan_duration * 6/30,
          tan_cens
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
{
  df_sum = df_tandem = df_sep <- NULL
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
  df_list <- tandem_process(df, "Ret-spe", "control", "20")
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  df_list <- tandem_process(df, "Ret-spe", "control", "20", reverse = T)
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  
  for(i_ant in c("00", "10", "15", "20")){
    f_name <- paste("data_fmt/antenna_angle_Ret-spe_antenna_FM", i_ant, "df.feather",  sep="_")
    df <- arrow::read_feather(f_name)
    df_list <- tandem_process(df, "Ret-spe", "antenna", i_ant)
    df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
    df_list <- tandem_process(df, "Ret-spe", "antenna", i_ant, reverse = T)
    df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  }
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
  df_list <- tandem_process(df, "Cop-for", "control", "20")
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  df_list <- tandem_process(df, "Cop-for", "control", "20", reverse = T)
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  
  df <- arrow::read_feather("data_fmt/antenna_angle_Hod-sjo_control_FM_20_df.feather")
  df_list <- tandem_process(df, "Hod-sjo", "control", "20")
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
  df_list <- tandem_process(df, "Hod-sjo", "control", "20", reverse = T)
  df_sum <- rbind(df_sum, df_list[[1]]); df_tandem <- rbind(df_tandem, df_list[[2]]); df_sep <- rbind(df_sep, df_list[[3]])
}
# -------------------------------------------------------------------------------- #

#
{
  # tandem proportion
  {
    df_sum$color <- ifelse(df_sum$tandem_prop > 0.45, "Above .5", ".5 or Below")
    df_sum$antenna <- factor(df_sum$antenna, levels = rev(unique(df_sum$antenna)))
    ggplot(subset(df_sum, species == "Ret-spe"), 
           aes(x = paste(antenna, experiments, sep = "-"), y = tandem_prop,
               fill = reverse)) +
      scale_x_discrete(labels = c(
        "20-control" = "Control",
        "20-antenna" = "no cut",
        "15-antenna" = "Half cut",
        "10-antenna" = "Full cut",
        "00-antenna" = "No antenna"
      )) +
      geom_boxplot(width = .5, alpha = .25) +
      geom_point(aes(group = reverse), 
                 position = position_dodge(width = .5),
                 alpha = 0.6, shape = 21) +
      scale_fill_viridis(discrete = T) +
      scale_color_viridis(discrete = T) +
      theme_classic()+
      theme(legend.position = "none", aspect.ratio = 0.75) +
      labs(x = "Proportion of time spent in tandem", y = "")
    ggsave("output/tandem_prop_Ret.pdf", width = 4, height = 3)  
    
    #
    df_sum$color <- ifelse(df_sum$tandem_prop > .5, "Above .5", ".5 or Below")
    df_temp <- subset(df_sum, experiments == "antenna" & antenna != "00" & !reverse)
    df_temp$antenna <-  factor(df_temp$antenna, levels = c(20,15,10))
    ggplot(df_temp, 
           aes(x = antenna, y = tandem_prop)) +
      scale_x_discrete(labels = c(
        "20" = "Control",
        "15" = "Half cut",
        "10" = "Full cut"
      )) +
      geom_boxplot(width = .3, alpha = .25) +
      geom_point(aes(fill = color),
                 alpha = 0.6, shape = 21) +
      geom_hline(yintercept = .5, lty = 2, alpha=.5) +
      scale_y_continuous(breaks = c(0, 0.5, 1)) + 
      scale_fill_viridis(discrete = T, option="B", end = .5) +
      theme_classic()+
      theme(legend.position = "none", aspect.ratio = 1) +
      labs(y = "Proportion of time spent in tandem", x = "")
    ggsave("output/tandem_prop_Ret_fig.pdf", width = 3, height = 3)  
  }
  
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
    df_temp <- subset(df_tandem, antenna == "20" & !reverse & species == "Ret-spe")
    g <- ggsurvplot(
      fit      = survfit(Surv(tan_duration, tan_cens) ~ experiments, 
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
      theme(aspect.ratio = 0.75,
            legend.position = c(0.75,0.75),
            legend.title = element_blank() )
    m <- coxme(Surv(tan_duration, tan_cens) ~ experiments + (1|name), data = df_temp)
    Anova(m)
    multicomparison<-glht(m, linfct = mcp(antenna = "Tukey"))
    summary(multicomparison)
    
    
    
    #
    df_temp <- subset(df_sep, experiments == "antenna" & !reverse)
    g <- ggsurvplot(
      fit      = survfit(Surv(sep_duration) ~ antenna, 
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
      theme(aspect.ratio = 0.75,
            legend.position = c(0.75,0.75),
            legend.title = element_blank() )
    ggsave("output/Separation_Ret_antenna_fig.pdf", width = 4, height = 3)  
    
    df_temp$antenna <- factor(df_temp$antenna)
    m <- coxme(Surv(sep_duration) ~ antenna + (1|name), data = df_temp)
    Anova(m)
    multicomparison<-glht(m, linfct = mcp(antenna = "Tukey"))
    summary(multicomparison)
  }
}
  


df <- arrow::read_feather("data_fmt/antenna_angle_Ret-spe_control_FM_20_df.feather")
df <- subset(df, sex == "M")
tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Ret-spe"]*1.1,
                                       df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
df <- df[df$video %in% tandem_pair,]
floor_frame <- min(tapply(df$frame, df$video, max))
df <- df[df$frame < floor_frame, ]

## fTip_mHead
df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis, lag = 30), rep(NA, 30))
df$fTip_mHead_dis_diff[df$frame > floor_frame - 30] <- NA
df$approch <- (df$fTip_mHead_dis_diff < 0)*1

df$tandem <- df$fTip_mHead_dis < antenna_length["Ret-spe"]

df_sep_sum <- NULL
df_sep <- NULL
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
    
    df_temp_sep$separating <- df_temp_sep$frame < df_temp_sep$frame[df_temp_sep$fTip_mHead_dis >= 2.6][1]
    df_sep <- rbind(df_sep,
                    data.frame(
                      df_temp_sep,
                      sep_event = i
                    )
    )
    
    
  }

}

ggplot(df_sep_sum) +
  geom_point(aes(x = max_sep_dis, y = m_speed * total_time - max_sep_dis)) +
  scale_x_log10() +
  scale_y_log10() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red")

ggplot(df_sep_sum) +
  geom_point(aes(x = max_sep_dis, y = f_speed)) +
  scale_x_log10() +
  scale_y_log10() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red")

sum(df_sep_sum$total_time/30 <= 1) / length(df_sep_sum$total_time)
sum(df_sep_sum$max_sep_dis <= antenna_length["Ret-spe"]*2) / length(df_sep_sum$total_time)
quantile(df_sep_sum$max_sep_dis, 0.90)


df_sep_sum$log_total_time <- log10(df_sep_sum$total_time/30)
df_sep_sum$log_max_sep_dis <- log10(df_sep_sum$max_sep_dis)

candidate_breakpoints <- log10(seq(2, 5, 0.01))
results <- data.frame(breakpoint = numeric(),
                      aic = numeric())
for (bp in candidate_breakpoints) {
  df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= bp, "below", "above")
  model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
  results <- rbind(results, data.frame(breakpoint = bp, aic = AIC(model)))
}
best_breakpoint <- results$breakpoint[which.min(results$aic)]
threshold = 10^best_breakpoint

df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= best_breakpoint, "below", "above")
model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
r <- summary(model)

model_below <- lmer(log_total_time ~ log_max_sep_dis + (1|video), data =  subset(df_sep_sum, segment == "below"))
model_above <- lmer(log_total_time ~ log_max_sep_dis + (1|video), data =  subset(df_sep_sum, segment == "above"))
r_squared_below <- r.squaredGLMM(model_below)
r_squared_above <- r.squaredGLMM(model_above)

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
  scale_x_continuous(breaks = log10(c(2, threshold, 5, 10, 20, 50)),  # Tick marks at log-transformed positions
                     labels = c(2, round(threshold,1), 5, 10, 20, 50)) +       # Labels as real values
  scale_y_continuous(labels = function(x) 10^x) +
  theme_classic()+
  geom_vline(xintercept = log10(threshold), color = "red", linetype = "dashed", size = 0.8)+
  annotate("segment", 
           x = x1[1], y = y1[1], xend = x1[2], yend = y1[2], 
           color = "blue", size = 1) +
  annotate("segment", 
           x = x2[1], y = y2[1], xend = x2[2], yend = y2[2], 
           color = "blue", size = 1)
ggsave("output/separation_time_dis.pdf", width = 3, height = 3)

fit <- survfit(Surv(total_time/30, cens)~1, data = df_sep_sum)
ggsurvplot(fit, data = df_sep_sum) 


ggplot(df_sep_sum, aes(x = max_sep_dis))+
  stat_ecdf(geom = "step", size = 1)+
  scale_x_log10()

ggplot(df_sep_sum, aes(x = (max_sep_dis)))+
  geom_histogram(aes(y = ..density..), binwidth = .5, )+
  #scale_y_log10()+ scale_x_log10()
  geom_density()

# Calculate MAD-based Z-scores
distance <- df_sep_sum$max_sep_dis
mad <- mad(distance)
median_distance <- median(distance)
modified_z_scores <- (distance - median_distance) / mad

# Identify outliers
outliers <- distance[abs(modified_z_scores) > 4]
min(outliers)

table(round(df_sep_sum$max_sep_dis,1))

ggplot(df_sep_sum, aes(x = total_time/30))+
  stat_ecdf(geom = "step", size = 1)+
  scale_x_log10()




df_temp <- subset(df, video == "Rspe_55_FM_460_1"  & frame > 9800 & frame < 11800)
ggplot(data = df_temp)+
  geom_point(aes(x = frame/30, y = fTip_mHead_dis, col = tandem))+
  geom_hline(yintercept = antenna_length["Ret-spe"])+
  ylim(c(0.01,25)) +
  scale_color_viridis(discrete = T, option = "A", end = .5) +
  theme_classic()+
  labs(x = "Time (sec)",
       y = "Leader-follower distance (mm)", title = "") +
  theme(legend.position = "none")
ggsave("output/dis_timedevelop_example.pdf", width = 3, height = 1.5)



ggplot(subset(df, fTip_mHead_dis <= 10))+
  geom_vline(xintercept = antenna_length["Ret-spe"]) + 
  geom_vline(xintercept = 0.465696) +
  stat_smooth(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2])+
  stat_smooth(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1])+
  coord_cartesian(ylim = c(0, 24))+
  theme_classic()+
  labs(x = "Leader-follower distance (mm)",
       y = "Speed (mm/sec)", title = "")
ggsave("output/Ret-spe_speed.pdf", width = 3, height = 3)

df$speed_diff <- df$fspeed-df$mspeed
ggplot(subset(df, fTip_mHead_dis <= 10))+
  geom_vline(xintercept = antenna_length["Ret-spe"]) + 
  geom_vline(xintercept = 0.465696) +
  geom_hline(yintercept = 0.) +
  stat_smooth(aes(x = fTip_mHead_dis, y = speed_diff*30), col=viridis(2)[2])+
  coord_cartesian(ylim = c(-10, 10))+
  theme_classic()+
  labs(x = "Leader-follower distance (mm)",
       y = "Speed (mm/sec)", title = "")

ggplot(subset(df, fTip_mHead_dis <= 10))+
  geom_vline(xintercept = antenna_length["Ret-spe"]) + 
  geom_vline(xintercept = 0.465696) +
  geom_hline(yintercept = 0) +
  stat_smooth(aes(x = fTip_mHead_dis, y = facc*30), col=viridis(2)[2])+
  stat_smooth(aes(x = fTip_mHead_dis, y = macc*30), col=viridis(2)[1])+
  coord_cartesian(ylim = c(-1.5, 1.5))+
  theme_classic()+
  labs(x = "Leader-follower distance (mm)",
       y = "Acceleration (mm/sec2)", title = "")
ggsave("output/Ret-spe_acc.pdf", width = 3, height = 3)


dfstat <- subset(df, fTip_mHead_dis <= 10)
r <- lmer(fspeed-mspeed ~ (1|video), data=subset(df, fTip_mHead_dis < 0.46))
Anova(r)
colnames(df)

truehist(df_sep_sum$start_attraction_point, nbins = 1001, xlim=c(3,10))

df_sep$fTip_mHead_dis_round <- round(df_sep$fTip_mHead_dis)

ggplot(subset(df_sep, !separating & fTip_mHead_dis > 2.6 & fTip_mHead_dis < 10.5))+
  geom_hline(yintercept = .5, linetype = 2, linewidth = 1, alpha = .6) + 
  
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun = 'mean', geom = 'line') +
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun = 'mean', geom = 'point') +
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun.data = 'mean_cl_normal', geom = 'ribbon', alpha = 0.2) +
  theme_classic()+
  coord_cartesian(xlim=c(2.6, 10), ylim=c(0, 1)) +
  scale_y_continuous(breaks = c(0, 0, 1)) +
  xlab("Leader-follower distance (mm)")+
  ylab("Probability to approach")+
  theme(axis.title = element_text(size = 9),
        axis.text = element_text(size = 7),
        aspect.ratio = 1/1.6180339887,
        panel.background = element_blank()
  ) 












df <- arrow::read_feather("data_fmt/antenna_angle_Cop-for_control_FM_20_df.feather")
df <- subset(df, sex == "M")
tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < antenna_length["Cop-for"]*1.1,
                                       df$video, sum, na.rm = T)/length(unique(df$frame)) > 0.5]
df <- df[df$video %in% tandem_pair,]
floor_frame <- min(tapply(df$frame, df$video, max))
df <- df[df$frame < floor_frame, ]

## fTip_mHead
df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis, lag = 30), rep(NA, 30))
df$fTip_mHead_dis_diff[df$frame > floor_frame - 30] <- NA
df$approch <- (df$fTip_mHead_dis_diff < 0)*1

df$tandem <- df$fTip_mHead_dis < antenna_length["Cop-for"]

df_sep_sum <- NULL
df_sep <- NULL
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
                          video = df_temp_sep[1,]$video, sep_event = i
                        )
                        
    )
    
    df_temp_sep$separating <- df_temp_sep$frame < df_temp_sep$frame[df_temp_sep$fTip_mHead_dis >= 2.6][1]
    df_sep <- rbind(df_sep,
                    data.frame(
                      df_temp_sep,
                      sep_event = i
                    )
    )
    
    
  }
  
}

df_sep_sum$log_total_time <- log10(df_sep_sum$total_time/30)
df_sep_sum$log_max_sep_dis <- log10(df_sep_sum$max_sep_dis)

candidate_breakpoints <- log10(seq(3, 6, 0.01))
results <- data.frame(breakpoint = numeric(),
                      aic = numeric())
for (bp in candidate_breakpoints) {
  df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= bp, "below", "above")
  model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
  results <- rbind(results, data.frame(breakpoint = bp, aic = AIC(model)))
}
best_breakpoint <- results$breakpoint[which.min(results$aic)]
threshold = 10^best_breakpoint

df_sep_sum$segment <- ifelse(df_sep_sum$log_max_sep_dis <= best_breakpoint, "below", "above")
model <- lmer(log_total_time ~ log_max_sep_dis * segment + (1|video), data = df_sep_sum)
r <- summary(model)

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
  scale_x_continuous(breaks = log10(c(2, threshold, 5, 10, 20, 50)),  # Tick marks at log-transformed positions
                     labels = c(2, round(threshold,1), 5, 10, 20, 50)) +       # Labels as real values
  scale_y_continuous(labels = function(x) 10^x) +
  theme_classic()+
  geom_vline(xintercept = log10(threshold), color = "red", linetype = "dashed", size = 0.8)+
  annotate("segment", 
           x = x1[1], y = y1[1], xend = x1[2], yend = y1[2], 
           color = "blue", size = 1) +
  annotate("segment", 
           x = x2[1], y = y2[1], xend = x2[2], yend = y2[2], 
           color = "blue", size = 1)
ggsave("output/separation_time_dis.pdf", width = 3, height = 3)

ggplot(subset(df, fTip_mHead_dis <= 10))+
  geom_vline(xintercept = antenna_length["Cop-for"]) + 
  geom_vline(xintercept = 0.465696) +
  stat_smooth(aes(x = fTip_mHead_dis, y = fspeed*30), col=viridis(2)[2])+
  stat_smooth(aes(x = fTip_mHead_dis, y = mspeed*30), col=viridis(2)[1])+
  coord_cartesian(ylim = c(0, 24))+
  theme_classic()+
  labs(x = "Leader-follower distance (mm)",
       y = "Speed (mm/sec)", title = "")
ggsave("output/Cop-for_speed.pdf", width = 3, height = 3)


truehist(df_sep_sum$start_attraction_point, nbins = 1001, xlim=c(3,10))

df_sep$fTip_mHead_dis_round <- round(df_sep$fTip_mHead_dis)

ggplot(subset(df_sep, !separating & fTip_mHead_dis > 2.6 & fTip_mHead_dis < 10.5))+
  geom_hline(yintercept = .5, linetype = 2, linewidth = 1, alpha = .6) + 
  
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun = 'mean', geom = 'line') +
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun = 'mean', geom = 'point') +
  stat_summary(aes(x = fTip_mHead_dis_round, y = approch),
               fun.data = 'mean_cl_normal', geom = 'ribbon', alpha = 0.2) +
  theme_classic()+
  coord_cartesian(xlim=c(2.6, 10), ylim=c(0, 1)) +
  scale_y_continuous(breaks = c(0, 0, 1)) +
  xlab("Leader-follower distance (mm)")+
  ylab("Probability to approach")+
  theme(axis.title = element_text(size = 9),
        axis.text = element_text(size = 7),
        aspect.ratio = 1/1.6180339887,
        panel.background = element_blank()
  ) 
