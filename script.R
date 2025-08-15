library(MatchIt)
library(dplyr)
library(ggplot2)
library(tableone)
library(RItools)
library(Hmisc)
library(readxl)
library(Matching)
library(rbounds)
library(lmtest)
library(sandwich)
library(cobalt)
library(effsize)
library(EValue)
library(Rmisc)
library(epitools)


df <- read_excel("final.xlsx")
df$SEX <- as.factor(df$SEX)
df$ASA <- as.factor(df$ASA)
df$SHORTPROCEDURE <- as.factor(df$SHORTPROCEDURE)
df$CAD <- as.factor(df$CAD)
df$OSA <- as.factor(df$OSA)
df$COPD <- as.factor(df$COPD)
df$DM <- as.factor(df$DM)
df$GA <- as.factor(df$GA)
df$PONV <- as.factor(df$PONV)
df$SIGPAIN <- as.factor(df$SIGPAIN)
df$DESAT <- as.factor(df$DESAT)
df$BYPASS <- if_else(df$P1LOS == 0, TRUE, FALSE)
df$TREAT <- if_else(df$GA == "N", TRUE, FALSE)

CreateTableOne(vars = c("SEX", "AGE", "BMI", "ASA", "SHORTPROCEDURE", "CAD", "COPD", "OSA", "DM"), data = df, strata = "GA")
CreateTableOne(vars = c("BYPASS", "PONV", "SIGPAIN", "DESAT"), data = df, strata = "GA")

df %>% group_by(GA) %>% dplyr::summarise(Median = median(PREPLOS),IQR = IQR(PREPLOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(ORLOS),IQR = IQR(ORLOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(P1LOS),IQR = IQR(P1LOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(P2LOS),IQR = IQR(P2LOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(RECLOS),IQR = IQR(RECLOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(TLOS),IQR = IQR(TLOS))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(MORPHINE),IQR = IQR(MORPHINE))
df %>% group_by(GA) %>% dplyr::summarise(Median = median(VSA),IQR = IQR(VSA))


m.nnc <- matchit(TREAT ~ AGE + BMI + SEX + ASA, data = df, method = "nearest")
m.nnc.data <- match.data(m.nnc)

m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(PREPLOS),IQR = IQR(PREPLOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(ORLOS),IQR = IQR(ORLOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(P1LOS),IQR = IQR(P1LOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(P2LOS),IQR = IQR(P2LOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(RECLOS),IQR = IQR(RECLOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(TLOS),IQR = IQR(TLOS))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(MORPHINE),IQR = IQR(MORPHINE))
m.nnc.data %>% group_by(GA) %>% dplyr::summarise(Median = median(VSA),IQR = IQR(VSA))

smd_table <- bal.tab(m.nnc, un = TRUE)
smd_table

CreateTableOne(vars = c("SEX", "AGE", "BMI", "ASA", "SHORTPROCEDURE", "CAD", "COPD", "OSA", "DM"), data = m.nnc.data, strata = "GA")
CreateTableOne(vars = c("BYPASS", "PONV", "SIGPAIN", "DESAT"), data = m.nnc.data, strata = "GA")


shapiro.test(subset(m.nnc.data$PREPLOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$PREPLOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$ORLOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$ORLOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$P1LOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$P1LOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$P2LOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$P2LOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$RECLOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$RECLOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$TLOS, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$TLOS, m.nnc.data$GA == "N"))
shapiro.test(subset(m.nnc.data$MORPHINE, m.nnc.data$GA == "Y"))
shapiro.test(subset(m.nnc.data$MORPHINE, m.nnc.data$GA == "N"))



prep_d <- cohen.d(subset(m.nnc.data$PREPLOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$PREPLOS, m.nnc.data$GA == "N"))
or_d <- cohen.d(subset(m.nnc.data$ORLOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$ORLOS, m.nnc.data$GA == "N"))
p1_d <- cohen.d(subset(m.nnc.data$P1LOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$P1LOS, m.nnc.data$GA == "N"))
p2_d <- cohen.d(subset(m.nnc.data$P2LOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$P2LOS, m.nnc.data$GA == "N"))
rec_d <- cohen.d(subset(m.nnc.data$RECLOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$RECLOS, m.nnc.data$GA == "N"))
los_d <- cohen.d(subset(m.nnc.data$TLOS, m.nnc.data$GA == "Y"), subset(m.nnc.data$TLOS, m.nnc.data$GA == "N"))
opioid_d <- cohen.d(subset(m.nnc.data$MORPHINE, m.nnc.data$GA == "Y"), subset(m.nnc.data$MORPHINE, m.nnc.data$GA == "N"))
painscore_d <- cohen.d(subset(m.nnc.data$VSA, m.nnc.data$GA == "Y"), subset(m.nnc.data$VSA, m.nnc.data$GA == "N"))


prep_w <- wilcox.test(PREPLOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
or_w <- wilcox.test(ORLOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
p1_w <- wilcox.test(P1LOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
p2_w <- wilcox.test(P2LOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
rec_w <- wilcox.test(RECLOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
los_w <- wilcox.test(TLOS ~ TREAT, data = m.nnc.data, conf.int = TRUE)
opioid_w <- wilcox.test(MORPHINE ~ TREAT, data = m.nnc.data, conf.int = TRUE)
painscore_w <- wilcox.test(VSA ~ TREAT, data = m.nnc.data, conf.int = TRUE)


ponv_f <- fisher.test(m.nnc.data$PONV, m.nnc.data$TREAT)
bypass_f <- fisher.test(m.nnc.data$BYPASS, m.nnc.data$TREAT)
sigpain_f <- fisher.test(m.nnc.data$SIGPAIN, m.nnc.data$TREAT)
#desat_f <- fisher.test(m.nnc.data$DESAT, m.nnc.data$GA)
desat_event <- m.nnc.data$DESAT
desat_group <- m.nnc.data$TREAT
desat_tbl <- table(desat_group, desat_event)
desat_tbl_crr <- desat_tbl + 0.5
desat_or <- (0.5 * 56.5 / 6.5/62.5)
desat_se <- sqrt(1/0.5 + 1/56.5 + 1/6.5 + 1/62.5)
desat_ci <- c(exp(log(desat_or)-1.96*desat_se), exp(log(desat_or)+1.96*desat_se))
desat_p <- 2 * (1-pnorm(abs(log(desat_or)/desat_se)))

prep_w
or_w
p1_w
p2_w
rec_w
los_w
opioid_w
painscore_w

ponv_f
bypass_f
sigpain_f
desat_or
desat_ci
desat_p

prep_e <- evalues.MD(prep_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))
or_e <- evalues.MD(or_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))
p1_e <- evalues.MD(p1_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))
p2_e <- evalues.MD(p2_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))
rec_e <- evalues.MD(rec_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))
los_e <- evalues.MD(los_d$estimate, prep_d$sd/sqrt(nrow(m.nnc.data)))

prep_e
or_e
p1_e
p2_e
rec_e
los_e
