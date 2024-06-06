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


f_name <- paste("data_fmt/antenna_angle", 
                "Ret-spe", "control", "FM", "20", 
                "df.feather",  sep="_")
df <- arrow::read_feather(f_name)
df_antenna <- subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                       mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)

tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/max(df$frame) > 0.5]
df <- df[df$video %in% tandem_pair,]

# solo antenna_move
f_name <- paste("data_fmt/antenna_angle", 
                "Ret-spe", "control", "F", "20", 
                "df.feather",  sep="_")
df_F <- arrow::read_feather(f_name)
df_F$antenna_r_diff <- c(abs(diff(df_F$angle_antenna_r)), NA)
df_F$antenna_r_diff[which(df_F$frame==0)-1] = NA

df_F$antenna_l_diff <- c(abs(diff(df_F$angle_antenna_l)), NA)
df_F$antenna_l_diff[which(df_F$frame==0)-1] = NA

f_name <- paste("data_fmt/antenna_angle", 
                "Ret-spe", "control", "M", "20", 
                "df.feather",  sep="_")
df_M <- arrow::read_feather(f_name)
df_M$antenna_r_diff <- c(abs(diff(df_M$angle_antenna_r)), NA)
df_M$antenna_r_diff[which(df_M$frame==0)-1] = NA

df_M$antenna_l_diff <- c(abs(diff(df_M$angle_antenna_l)), NA)
df_M$antenna_l_diff[which(df_M$frame==0)-1] = NA

fr_solo_mean <- mean(df_F$antenna_r_diff, na.rm=T)
fl_solo_mean <- mean(df_F$antenna_l_diff, na.rm=T)
mr_solo_mean <- mean(df_M$antenna_r_diff, na.rm=T)
ml_solo_mean <- mean(df_M$antenna_l_diff, na.rm=T)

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
x_end = 5.3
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
  ylab("Antenna movement (rad)") +
  annotate(geom = "segment", x = 5.05, y = fr_solo_mean,
           xend = x_end, yend = fr_solo_mean,
           color = viridis(2)[1], size = 0.25)+
  annotate(geom = "segment", x = 5.05, y = fl_solo_mean,
           xend = x_end, yend = fl_solo_mean,
           color = viridis(2)[1], size = 0.25, linetype = "dashed")+
  annotate(geom = "segment", x = 5.05, y = mr_solo_mean,
           xend = x_end, yend = mr_solo_mean,
           color = viridis(2)[2], size = 0.25)+
  annotate(geom = "segment", x = 5.05, y = ml_solo_mean,
           xend = x_end, yend = ml_solo_mean,
           color = viridis(2)[2], size = 0.25, linetype = "dashed")

ggsave(paste0("output/Ret-spe_control_antenna_move.pdf", sep=""), 
       width=3, height=2.5, bg = "transparent")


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


