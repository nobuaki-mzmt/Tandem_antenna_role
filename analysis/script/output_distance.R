library(data.table)
library(arrow)
library(ggplot2)
library(viridis)
library(stringr)
library(rstatix)
library(gridExtra)
library(gtable)
library(grid)

species = c("Cop-for", "Hod-sjo", "Ret-spe")
experiments = c("control", "antenna")
antenna = c("00", "10", "15", "20")


d_size <- data.frame(fread("data_fmt/df_bl_al.csv", header=T))

for(i_spe in species){
  for(i_exp in experiments){
    for(i_ant in antenna){
      f_name <- paste("data_fmt/pair_dis", 
                      i_spe, i_exp, "FM", i_ant, 
                      "df.feather",  sep="_")
      if(!file.exists(f_name)){
        next;
      }
      
      df <- arrow::read_feather(f_name)
      df_antenna = subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
      if(i_ant == "20"){
        antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                               mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
      } else {
        antenna_length = mean(df_antenna$antenna_l_length_male, na.rm = T)
      }
      
      name <- paste(i_spe, "FM", i_ant, i_exp, sep="_")
      print(name)
      print(antenna_length)
      
      if(i_spe == "Ret-spe"){
        tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/max(df$frame) > 0.5]
        df <- df[df$video %in% tandem_pair,]
      }
      
      ## fTip_mHead
      df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis), NA)
      df$fTip_mHead_dis_diff[which(df$frame==0)-1] = NA
      df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
      df <- subset(df, fTip_mHead_dis <= 5)
      
      #plot(log10(table(df$fTip_mHead_dis)))
      
      d_stat <- NULL
      for(i_dis in sort(unique(df$fTip_mHead_dis))){
        df_t <- subset(df, fTip_mHead_dis == i_dis)
        df_t <- na.omit(df_t)
        #print(paste(i_dis, dim(df_t)[1]))
        if(dim(df_t)[1] < 1){
          d_stat <- rbind(d_stat,        
                          data.frame(
                            dis = i_dis,
                            n = dim(df_t)[1],
                            t = NA,
                            df = NA,
                            p = NA,
                            effsize = NA,
                            magnitude = NA
                          )
          )
          next;
        }
        res_t <- t_test(fTip_mHead_dis_diff ~ 1, mu=0, data = df_t)
        res_d <- cohens_d(fTip_mHead_dis_diff ~ 1, mu=0, data = df_t)
        d_stat <- rbind(d_stat,        
                        data.frame(
                          dis = i_dis,
                          n = dim(df_t)[1],
                          t = res_t$statistic,
                          df = res_t$df,
                          p = res_t$p,
                          effsize = res_d$effsize,
                          magnitude = res_d$magnitude
                        )
        )
      }
      sig <- d_stat$p * 50 < 0.05
      
      #d_stat
      #print(d_stat[max(which(d_stat$effsize < -1.0 & d_stat$p * 50 < 0.05)),])
      
      p1 <- ggplot(df)+
        geom_hline(yintercept = 0, linetype = 2, linewidth = 1, alpha = .6) + 
        #geom_vline(xintercept = d_stat[max(which(d_stat$effsize < 0 & d_stat$p < 0.05)),"dis"])+
        geom_vline(xintercept = antenna_length) + 
        stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                     fun = 'mean', 
                     geom = 'line') +
        stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                     fun = 'mean', geom = 'point', 
                     shape = 21, fill = viridis(2)[(2-sig*1)]) +
        stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                     fun.data = 'mean_cl_normal',
                     geom = 'ribbon', alpha = 0.2) +
        scale_fill_viridis(discrete = T)+
        theme_classic()+
        coord_cartesian(xlim=c(0, 5), ylim=c(-.15, 0.15)) +
        scale_y_continuous(breaks = c(-0.1, 0, 0.1)) +
        xlab("Leader-follower distance (mm)")+
        ylab("Distance change (mm)")+
        theme(axis.title = element_text(size = 9),
              axis.text = element_text(size = 7),
              aspect.ratio = 1/1.6180339887,
              panel.background = element_blank()
        ) 
      
      p2 <- ggplot(df, aes(x=fTip_mHead_dis))+
        geom_histogram(binwidth = 0.1, fill = "#333333", color="black")+
        geom_vline(xintercept = antenna_length) + 
        ylab("Count")+
        theme_classic()+
        coord_cartesian(xlim=c(0, 5)) +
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
      grid.newpage()
      grid.draw(g)
      ggsave(paste0("output", "/", name, "_fTip-mHead.png", sep=""), g,
             width=3, height=4, bg = "transparent")
        
      
      print(df[which(df$fTip_mHead_dis_diff == max(df$fTip_mHead_dis_diff, na.rm=T)),])
      print(tapply(df$fHead_mTip_dis, df$video, mean) - tapply(df$fTip_mHead_dis, df$video, mean))


      if(F){
        df <- arrow::read_feather(f_name)
        
        if(i_spe == "Ret-spe"){
          tandem_pair <- unique(df$video)[tapply(df$fHead_mTip_dis < 2, df$video, sum)/max(df$frame) > 0.5]
          df <- df[df$video %in% tandem_pair,]
        }
        
        ## fHead_mTip
        df$fHead_mTip_dis_diff <- c(diff(df$fHead_mTip_dis), NA)
        df$fHead_mTip_dis_diff[which(df$frame==0)-1] = NA
        df <- subset(df, fHead_mTip_dis < 5)
        df$fHead_mTip_dis <- round(df$fHead_mTip_dis, 1)
        
        #plot(log10(table(df$fTip_mHead_dis)))
        
        ggplot(df)+
          geom_hline(yintercept = 0, linetype = 2, linewidth = 1, alpha = .6) + 
          geom_vline(xintercept = antenna_length) + 
          stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                       fun = 'mean', 
                       geom = 'line') +
          stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                       fun = 'mean', 
                       geom = 'point') +
          stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                       fun.data = 'mean_cl_normal',
                       geom = 'ribbon', alpha = 0.2) +
          coord_cartesian(xlim=c(0, 5.2), ylim=c(-.15, 0.15))+
          theme_classic()+
          xlab("Leader-Follower dis (mm)")+
          ylab("Change in Leader-Follower dis (mm)")
        
        ggsave(paste0("output", "/", name, "_fHead-mTip.png", sep=""), width=8, height=6.2)
      }
    }
  }
}





{
  i_spe = "Ret-spe"
  i_exp = "control"
  i_ant = "20"
  f_name <- paste("data_fmt/pair_dis", i_spe, i_exp, "FM", i_ant, "df.feather",  sep="_")
  df <- arrow::read_feather(f_name)
  df <- subset(df, video != "Rspe_55_FM_455_3" & video != "Rspe_55_FM_458_1")
  
  df_antenna = subset(d_size, species == i_spe & antenna == i_ant & experiments == i_exp)
  antenna_length = mean( mean(df_antenna$antenna_r_length_male, na.rm = T), 
                         mean(df_antenna$antenna_l_length_male, na.rm = T), na.rm=T)
  
  tandem_pair <- unique(df$video)[tapply(df$fTip_mHead_dis < 2, df$video, sum)/max(df$frame) > 0.5]
  df <- df[df$video %in% tandem_pair,]
  
  ## fTip_mHead
  df$fTip_mHead_dis_diff <- c(diff(df$fTip_mHead_dis), NA)
  df$fTip_mHead_dis_diff[which(df$frame==0)-1] = NA
  df$fTip_mHead_dis <- round(df$fTip_mHead_dis, 1)
  df <- subset(df, fTip_mHead_dis <= 5)
  
  #plot(log10(table(df$fTip_mHead_dis)))
  
  d_stat <- NULL
  for(i_dis in sort(unique(df$fTip_mHead_dis))){
    df_t <- subset(df, fTip_mHead_dis == i_dis)
    df_t <- na.omit(df_t)
    #print(paste(i_dis, dim(df_t)[1]))
    if(dim(df_t)[1] < 1){
      d_stat <- rbind(d_stat,        
                      data.frame(
                        dis = i_dis,
                        n = dim(df_t)[1],
                        t = NA,
                        df = NA,
                        p = NA,
                        effsize = NA,
                        magnitude = NA
                      )
      )
      next;
    }
    res_t <- t_test(fTip_mHead_dis_diff ~ 1, mu=0, data = df_t)
    res_d <- cohens_d(fTip_mHead_dis_diff ~ 1, mu=0, data = df_t)
    d_stat <- rbind(d_stat,        
                    data.frame(
                      dis = i_dis,
                      n = dim(df_t)[1],
                      t = res_t$statistic,
                      df = res_t$df,
                      p = res_t$p,
                      effsize = res_d$effsize,
                      magnitude = res_d$magnitude
                    )
    )
  }
  sig <- d_stat$p * 50 < 0.05
  
  #d_stat
  #print(d_stat[max(which(d_stat$effsize < -1.0 & d_stat$p * 50 < 0.05)),])
  
  p1 <- ggplot(df)+
    geom_hline(yintercept = 0, linetype = 2, linewidth = 1, alpha = .6) + 
    #geom_vline(xintercept = d_stat[max(which(d_stat$effsize < 0 & d_stat$p < 0.05)),"dis"])+
    geom_vline(xintercept = antenna_length) + 
    stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                 fun = 'mean', geom = 'point', 
                 shape = 21, fill = viridis(2)[(2-sig*1)]) +
    stat_summary(aes(x = fTip_mHead_dis, y = fTip_mHead_dis_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    scale_fill_viridis(discrete = T)+
    theme_classic()+
    coord_cartesian(xlim=c(0, 5), ylim=c(-.1, 0.1)) +
    scale_y_continuous(breaks = c(-0.1, 0, 0.1)) +
    xlab("Leader-follower distance (mm)")+
    ylab("Distance change (mm)")+
    theme(axis.title = element_text(size = 9),
          axis.text = element_text(size = 7),
          aspect.ratio = 1/1.6180339887
    ) 
  
  p2 <- ggplot(df, aes(x=fTip_mHead_dis))+
    geom_histogram(binwidth = 0.1, fill = "#333333", color="black")+
    geom_vline(xintercept = antenna_length) + 
    ylab("Count")+
    theme_classic()+
    coord_cartesian(xlim=c(0, 5)) +
    scale_y_continuous(breaks = c(0, 60000))+
    theme(axis.text = element_text(size = 7),
          axis.title = element_blank(),
          axis.text.x = element_blank(),
          aspect.ratio = 1/5
    ) 
  
  g1 <- ggplotGrob(p1)
  g2 <- ggplotGrob(p2)
  g <- rbind(g2, g1, size = "first")
  g$widths <- unit.pmax(g1$widths, g2$widths)
  grid.newpage()
  grid.draw(g)
  ggsave(paste0("output", "/", name, "_fTip-mHead.pdf", sep=""), g, width=3, height=4)
}


print(df[which(df$fTip_mHead_dis_diff == max(df$fTip_mHead_dis_diff, na.rm=T)),])
print(tapply(df$fHead_mTip_dis, df$video, mean) - tapply(df$fTip_mHead_dis, df$video, mean))


if(T){
  df <- arrow::read_feather(f_name)
  
  if(i_spe == "Ret-spe"){
    tandem_pair <- unique(df$video)[tapply(df$fHead_mTip_dis < 2, df$video, sum)/max(df$frame) > 0.5]
    df <- df[df$video %in% tandem_pair,]
  }
  
  ## fHead_mTip
  df$fHead_mTip_dis_diff <- c(diff(df$fHead_mTip_dis), NA)
  df$fHead_mTip_dis_diff[which(df$frame==0)-1] = NA
  df <- subset(df, fHead_mTip_dis < 5)
  df$fHead_mTip_dis <- round(df$fHead_mTip_dis, 1)
  
  #plot(log10(table(df$fTip_mHead_dis)))
  
  ggplot(df)+
    geom_hline(yintercept = 0, linetype = 2, linewidth = 1, alpha = .6) + 
    geom_vline(xintercept = antenna_length) + 
    stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                 fun = 'mean', 
                 geom = 'line') +
    stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                 fun = 'mean', 
                 geom = 'point') +
    stat_summary(aes(x = fHead_mTip_dis, y = fHead_mTip_dis_diff),
                 fun.data = 'mean_cl_normal',
                 geom = 'ribbon', alpha = 0.2) +
    coord_cartesian(xlim=c(0, 5.2), ylim=c(-.15, 0.15))+
    theme_classic()+
    xlab("Leader-Follower dis (mm)")+
    ylab("Change in Leader-Follower dis (mm)")
  
  ggsave(paste0("output", "/", name, "_fHead-mTip.png", sep=""), width=8, height=6.2)
}
















