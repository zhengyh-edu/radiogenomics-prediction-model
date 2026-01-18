library(irr)
library(tidyverse)
rm(list = ls())
# step 1 icc
r1<-read.csv("",header=T,stringsAsFactors =F)
r2<-read.csv("",header=T,stringsAsFactors =F)
sum(colnames(r1) %in% colnames(r2))
r1[1:6,1:2]

icc_f <- function(x,y) {
  res <- icc(cbind(x,y), model="oneway",type="consistency")
  return(c(res$value,res$lbound,res$ubound))
}

r <- map2_dfr(r1[,-c(1,2)],r2[,-c(1,2)],icc_f)
r <- as.data.frame(t(r))
colnames(r)=c("icc read1 vs 2","low read1 vs 2","up read1 vs 2")
head(r)
r <- r[!is.na(r$`icc read1 vs 2`),]
result <- r[abs(r$`icc read1 vs 2`)>0.75,]

name <- row.names(result)
length(name)
# 
write.csv(result,"")
# step 2 plot

plot <- r %>% mutate(id=1:nrow(r))
colnames(plot)[1]="ICC"
plot <- plot %>%  mutate(ICC=abs(ICC))

ggplot(plot,aes(x=id,y=ICC))+
  ylim(c(0.5,1))+
  geom_point()+
  geom_abline(intercept = 0.75,slope=0,col="red")+
  labs(title = "",x="Features")+
  annotate(geom="text", x=0, y=0.75-0.03, label="0.75",col="red")+
  theme_bw()
# 
ggsave("icc.tiff")
# 保留特征>0.75
df_in <- read.csv("")
df_in$...1=NULL
df_in$X=NULL
library(dplyr)
df_in <- df_in %>%
  rename(event = event.x)
colnames(df_in)

df1<-df_in[,c(1:19)]
df2 <- df_in[,c(name)]
df_all <- df1 %>% bind_cols(df2)
write.csv(df_all,"")
