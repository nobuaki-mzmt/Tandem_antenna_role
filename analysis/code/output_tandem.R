library(data.table)
library(arrow)
library(ggplot2)
library(viridis)
library(stringr)
library(rstatix)

species = c("Cop-for", "Hod-sjo", "Ret-spe")
experiments = c("control", "antenna")
antenna = c("00", "10", "15", "20")

d_size <- data.frame(fread("data_fmt/df_bl_al.csv", header=T))

antenna_length <- NULL
for(i_spe in species){
  df_antenna = subset(d_size, species == i_spe & antenna == "20" & experiments == "control")
  antenna_length = c(antenna_length, mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                         mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T))
}
names(antenna_length) = species

df_tandem = df_sum = df_sep = df_sumall <- NULL
for(i_spe in species[c(1,3)]){
  for(i_exp in experiments){
    for(i_ant in antenna){
      f_name <- paste("data_fmt/pair_dis", i_spe, i_exp, "FM", i_ant, "df.feather",  sep="_")
      if(!file.exists(f_name)){
        next;
      }
      df <- arrow::read_feather(f_name)
      df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
      
      df$tandem <- df$fTip_mHead_dis < antenna_length[i_spe]
      
      df_sumall_temp <- data.frame(
        name =  unique(df$video),
        species = i_spe,
        experiments = i_exp,
        antenna = i_ant,
        tandem_time = tapply(df$tandem, df$video, sum),
        tandem_time_prop = tapply(df$tandem, df$video, sum)/max(df$frame)
      )
      df_sumall <- rbind(df_sumall, df_sumall_temp)
      tandem_pair <- unique(df$video)[tapply(df$tandem, df$video, sum)/max(df$frame) > 0.5]
      df <- df[df$video %in% tandem_pair,]
      
      videos <- unique(df$video)
      for(i_video in videos){
        df_temp <- subset(df, video == i_video)
        tandem <- df_temp$fTip_mHead_dis < antenna_length[i_spe]
        tandem <- tandem.smoothing(tandem, 5*30)
        if(sum(tandem)>0){
          tan.end <- which(tandem)[c(diff(which(tandem))>1,T)]
          tan.sta <- which(tandem)[c(T, diff(which(tandem))>1)]
        }
        tan_duration <- tan.end - tan.sta + 1
        sep_duration <- tan.sta[-1] - tan.end[-length(tan.end)] + 1
        
        tan_cens <- rep(1, length(tan_duration))
        tan_cens[tan.sta == 1 | tan.end == max(df_temp$frame)] <- 0
        
        # data summarize  
        df_sum_temp <- data.frame(
          name =  i_video,
          species = i_spe,
          experiments = i_exp,
          antenna = i_ant,
          tandem_total_duration = sum(tandem) / 30
        )
        
        df_tandem_temp <- data.frame(
          name =  i_video,
          species = i_spe,
          experiments = i_exp,
          antenna = i_ant,
          tan_duration = tan_duration / 30,
          tan_cens
        )
        
        if(length(sep_duration) > 0){
          df_sep_temp <- data.frame(
            name =  i_video,
            species = i_spe,
            experiments = i_exp,
            antenna = i_ant,
            sep_duration = sep_duration / 30
          )
          df_sep <- rbind(df_sep, df_sep_temp)
        }
        
        df_sum <- rbind(df_sum, df_sum_temp)
        df_tandem <- rbind(df_tandem, df_tandem_temp)
        
      }
    }
  }
}

library(ggpol)

df_sumall$color <- ifelse(df_sumall$tandem_time_prop > 0.5, "Above .5", ".5 or Below")
ggplot(subset(df_sumall, species = "Ret_spe"), 
       aes(x=paste(antenna, experiments, sep = "-"), y = tandem_time_prop)) +
  #geom_boxplot(outlier.shape = NA) +
  geom_point(aes(color = color), position = position_jitter(width = 0.2), alpha = 0.6)+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "black")
  

library(survminer)
library(rstatix)
require(coxme)

ggsurvplot(
  fit      = survfit(Surv(tan_duration, tan_cens) ~ antenna, 
                     type = "kaplan-meier", 
                     data = subset(df_tandem, species == "Ret-spe")),
  conf.int = TRUE,
  xlab     = "Duration (sec)", 
  ylab     = "Probability of tandem run",
  censor   = FALSE,
  linetype = "antenna",
  xlim     = c(0,100),
  break.time.by = 100,
  ggtheme  = theme_classic()
) 


ggsurvplot(
  fit      = survfit(Surv(sep_duration) ~ antenna, 
                     type = "kaplan-meier", 
                     data = subset(df_sep, species == "Ret-spe")),
  conf.int = TRUE,
  xlab     = "Duration (sec)", 
  ylab     = "Probability of tandem run",
  censor   = FALSE,
  linetype = "antenna",
  xlim     = c(0,200),
  break.time.by = 100,
  ggtheme  = theme_classic()
) 


ggsurvplot(
  fit      = survfit(Surv(tan_duration, tan_cens) ~ species, 
                     type = "kaplan-meier", 
                     data = subset(df_tandem, experiments == "control")),
  conf.int = TRUE,
  xlab     = "Duration (sec)", 
  ylab     = "Probability of tandem run",
  censor   = FALSE,
  xlim     = c(0,200),
  linetype = "species"
)

ggsurvplot(
  fit      = survfit(Surv(sep_duration) ~ species, 
                     type = "kaplan-meier", 
                     data = subset(df_sep, experiments == "control")),
  conf.int = TRUE,
  xlab     = "Duration (sec)", 
  ylab     = "Probability of tandem run",
  censor   = FALSE,
  xlim     = c(0,200),
  linetype = "species"
)

ggsurv + 
  scale_x_continuous(breaks = seq(0,600,200)) +
  scale_y_continuous(breaks = seq(0,1,1)) +
  scale_color_viridis(discrete = T, option = "D", end=1,
                      labels=c("C. formosanus", "H. sjostedti", "R. speratus")) +
  scale_fill_viridis(discrete = T, option = "D", end=1) +
  scale_linetype(guide="none") +
  theme_bw()+
  theme(strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = c(0.7, 0.8),
        #panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(face = "italic", size=12),
        text = element_text(size = 12)) +
  guides(fill = "none")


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