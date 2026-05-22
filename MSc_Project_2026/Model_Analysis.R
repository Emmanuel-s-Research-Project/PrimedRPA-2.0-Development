getwd()
setwd("MSc_Project_2026")

library(mgcv)

df = read.csv("DNA_model.csv")

length(unique(dfLowTheta$MM_Count))

sapply(df[, c("Length", "GC_Frac", "MM_Count", "Gini", "Pos_COM")], function(x) length(unique(x)))

gam_model_final <- gam(
  Theta ~
    as.factor(Length) +   
    s(GC_Frac, k = 9) +   # Keep: At mathematical limit (9 unique values)
    s(MM_Count, k = 9) +  # Keep: At mathematical limit (9 unique values)
    s(Gini, k = 20) +     # Increased from 10 to 20
    s(Pos_COM, k = 20),   # Increased from 10 to 20
  family = betar(link = "logit"),
  data = df
)


plot(gam_model, pages=1, shift = coef(gam_model_final)[1], 
     trans = plogis)
summary(gam_model)
gam.check(gam_model)

library(dplyr)

# Create the logical column (or just use Theta < 0.05 directly)
df <- df %>%
  mutate(`Low Theta` = Theta < 0.05)


df_low <- subset(df, LowTheta == TRUE)

sapply(df_low[, c("Length", "GC_Frac", "MM_Count", "Gini", "Pos_COM")], function(x) length(unique(x)))

# Fit the GAM model
gam_model1 <- gam(
  Theta ~
    as.factor(Length) +
    s(GC_Frac, k = 7) +
    s(MM_Count, k = 5) +
    s(Gini, k = 10) +
    s(Pos_COM, k = 10),
  family = betar(link = "logit"),
  method = 'REML',
  data = df_low
) # produces an error

sum(df_low$Theta == 0) / nrow(df_low) # Proportion of values that are zero
summary(df_low$Theta)
unique(df_low=$Theta) # it is clear that every value is zero - this analysis may not work for it

sum(df$LowTheta == TRUE) # 4524 are low theta - can run a binomial model now?

# 1. Create a binary flag in your larger dataset

# 2. Run a logistic GAM (binomial family)
gam_logistic <- gam(
  LowTheta ~ as.factor(Length) + 
    s(GC_Frac, k = 9) + 
    s(MM_Count, k = 9) + 
    s(Gini, k = 20) + 
    s(Pos_COM, k = 20), 
  family = binomial(link = "logit"), 
  data = df
)

summary(gam_logistic)
plot(gam_logistic, pages = 1,  shift = coef(gam_logistic)[1], 
     trans = plogis)

library(ggplot2)
library(ggpubr)

ggplot(df, aes(x = factor(MM_Count), y = Theta)) +
  geom_boxplot() +
  theme_pubr() +
  labs(x = "MM Count") 
library(ggplot2)

ggplot(df, aes(x = factor(MM_Count), y = Theta, fill = factor(MM_Count))) +
  geom_boxplot(outlier.shape = NA) +                        
  scale_fill_viridis_d(option = "viridis", alpha = 0.8)+                     
  labs(x = "MM Count", y = "Theta", title = "Distribution of Theta by MM Count") +
  theme_minimal() +                 
  theme_pubr() +
  theme(legend.position = "none")                           

