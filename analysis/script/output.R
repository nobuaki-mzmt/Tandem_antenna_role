{
  library(data.table)
  
  library(ggplot2)
  library(viridis)

}

d.tandem <- data.frame(fread("data/df_video.csv", header=T))

d.plot <- rbind(
  data.frame(
    d.tandem$video,
    treat = paste(d.tandem$experiments, d.tandem$antenna, sep="_"),
    leader = "Female",
    prop = d.tandem$f_lead_tandem_frame/d.tandem$total_frame
  ),
  data.frame(
    d.tandem$video,
    treat = paste(d.tandem$experiments, d.tandem$antenna, sep="_"),
    leader = "Male",
    prop = d.tandem$m_lead_tandem_frame/d.tandem$total_frame
  )
)

ggplot(d.plot, aes(x=treat, y=prop, col=leader))+
  geom_point(aes(y=prop), size=.25 ,alpha = .5,
             position = position_jitterdodge(jitter.width =  .1, dodge.width = .4)) +
  stat_summary(fun = "mean", geom = "point", pch=1, size=1,
               position = position_dodge(width = .4))+
  scale_color_viridis(discrete = T, end=.5)+
  scale_x_discrete(labels=c("antenna_0" = "Antenna 0-0",
                            "antenna_1" = "Antenna 1-0",
                            "antenna_15" = "Antenna 1-.5",
                            "antenna_full" = "Antenna 1-1",
                            "control_full" = "Antenna 1-1 con"))+
  xlab("")+
  ylab("Proportion of time")+
  coord_flip()+
  theme_classic()+
  theme(legend.position = "top")+
  theme(axis.text = element_text(size = 8),
        axis.title = element_text(size = 10))
ggsave("output/tandem_prop.pdf", width=4, height=3)
ggsave("output/tandem_prop.png", width=4, height=3)
