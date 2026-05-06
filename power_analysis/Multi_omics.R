#H0:mu1=mu2. H1: mu1=!mu2
mu1=0     
mu2=1       
sd=1        
n=30        
alpha=0.05  
n_sim=10000 
reject_count=0
for (i in 1:n_sim) {
  group1=rnorm(n, mean = mu1, sd = sd)
  group2=rnorm(n, mean = mu2, sd = sd)
  test=t.test(group1, group2, var.equal = TRUE)
  if (test$p.value < alpha) {
    reject_count=reject_count + 1
  }
}
power_estimate=reject_count / n_sim
cat("Estimated Power:", power_estimate, "\n")



#improved code
run_power_sim=function(mu_diffs=c(0.5, 1.0, 1.5),
                          sd=1,
                          sample_sizes=seq(10, 100, by = 10),
                          alpha=0.05,
                          n_sim=1000) {
  

  results=data.frame()

  for (delta in mu_diffs) {
    f2=(delta^2) / (2*sd^2)
    for (n in sample_sizes) {
     reject_count=0
      for (i in 1:n_sim) {
        group1=rnorm(n, mean = 0, sd = sd)
        group2=rnorm(n, mean = delta, sd = sd)
        test=t.test(group1, group2, var.equal=TRUE)
        if (test$p.value < alpha) {
          reject_count=reject_count+1
        }
      }
      power=reject_count/n_sim
      
      results=rbind(results, data.frame(
        delta=delta,
        f2=round(f2, 3),
        n=n,
        power=power
      ))
    }
  }
  

  f2_levels=unique(results$f2)
  colors=rainbow(length(f2_levels))
  plot(NA, xlim=range(results$n), ylim=c(0, 1),
       xlab="Sample Size per Group",
       ylab="Estimated Power",
       main="Power vs Sample Size (by f² Effect Size)")
  for (i in seq_along(f2_levels)) {
    data_i=results[results$f2==f2_levels[i], ]
    lines(data_i$n, data_i$power, type="b", col=colors[i], pch=16)
  }
  abline(h=0.8, col="red", lty=2)
  legend("bottomright", legend=paste("f² =", f2_levels), col=colors, pch=16, 
         lty = 1)
  
  return(results)
}

#average
#error (eg.0.01 真值)

run_f2_level_power_sim=function(
    f2_all=seq(0.01, 0.4, by = 0.01),
    sd=1,
    sample_sizes=seq(10, 50, by = 10),
    alpha=0.05,
    n_sim=500  
) {
 
  
  classify_f2=function(f2) {
    if (f2 >= 0.35) return("Large (f² ≥ 0.35)")
    else if (f2 >= 0.15) return("Medium (0.15 ≤ f² < 0.35)")
    else if (f2 >= 0.02) return("Small (0.02 ≤ f² < 0.15)")
    else return(NA)
  }
  
  results=data.frame()
  
  for (f2 in f2_all) {
    level=classify_f2(f2)
    if (is.na(level)) next
    delta=sqrt(2 * sd^2 * f2)
    
    for (n in sample_sizes) {
      reject_count=0
      for (i in 1:n_sim) {
        g1=rnorm(n, mean = 0, sd = sd)
        g2=rnorm(n, mean = delta, sd = sd)
        test=t.test(g1, g2, var.equal = TRUE)
        if (test$p.value < alpha) {
          reject_count=reject_count + 1
        }
      }
      power=reject_count / n_sim
      results=rbind(results, data.frame(
        f2=f2,
        level=level,
        n=n,
        power=power
      ))
    }
  }
  
  avg_results=aggregate(power ~ level + n, data = results, FUN = mean)
  names(avg_results)[3]="mean_power" 
  
  levels_ordered=c("Small (0.02 ≤ f² < 0.15)",
                      "Medium (0.15 ≤ f² < 0.35)",
                      "Large (f² ≥ 0.35)")
  colors=rainbow(length(levels_ordered))
  
  plot(NA, xlim = range(sample_sizes), ylim = c(0, 1),
       xlab = "Sample Size per Group",
       ylab = "Average Estimated Power",
       main = "Average Power by Sample Size and f² Level")
  
  for (i in seq_along(levels_ordered)) {
    data_i <- avg_results[avg_results$level == levels_ordered[i], ]
    lines(data_i$n, data_i$mean_power, type = "b", col = colors[i], pch = 16)
  }
  
  abline(h = 0.8, col = "red", lty = 2)
  legend("bottomright", legend = levels_ordered,
         col = colors, lty = 1, pch = 16)
  
  return(avg_results)
}

power_results=run_f2_level_power_sim()







run_f2_level_power_sim=function(
    f2_all=seq(0.01, 0.4, by = 0.01),
    sd=1,
    sample_sizes=seq(10, 100, by = 10),
    alpha=0.05,
    n_sim1000,
    error_ratio=0.01  
) {
 
  classify_f2=function(f2) {
    if (f2 >= 0.35) return("Large (f² ≥ 0.35)")
    else if (f2 >= 0.15) return("Medium (0.15 ≤ f² < 0.35)")
    else if (f2 >= 0.02) return("Small (0.02 ≤ f² < 0.15)")
    else return(NA)
  }
  
  
  results=data.frame()
  
  for (f2 in f2_all) {
    level=classify_f2(f2)
    if (is.na(level)) next
    delta=sqrt(2 * sd^2 * f2)
    
    for (n in sample_sizes) {
      reject_count=0
      for (i in 1:n_sim) {
        g1=rbeta(n, mean = 0, sd = sd)
        error=error_ratio * delta * rnorm(1, mean = 0, sd = sd)
        g2=rbeta(n, mean = delta + error, sd = sd)
        
        test=t.test(g1, g2, var.equal = TRUE)
        if (test$p.value < alpha) {
          reject_count=reject_count + 1
        }
      }
      power=reject_count / n_sim
      results=rbind(results, data.frame(
        f2 = f2,
        level = level,
        n = n,
        power = power
      ))
    }
  }
  avg_results=aggregate(power ~ level + n, data = results, FUN = mean)
  names(avg_results)[3]="mean_power"

  levels_ordered=c("Small (0.02 ≤ f² < 0.15)",
                      "Medium (0.15 ≤ f² < 0.35)",
                      "Large (f² ≥ 0.35)")
  colors=rainbow(length(levels_ordered))
  
  plot(NA, xlim = range(sample_sizes), ylim = c(0, 1),
       xlab = "Sample Size per Group",
       ylab = "Average Estimated Power",
       main = paste0("Average Power by Sample Size and f² Level
                     \n(error ratio = ", error_ratio, ")"))
  
  for (i in seq_along(levels_ordered)) {
    data_i=avg_results[avg_results$level == levels_ordered[i], ]
    lines(data_i$n, data_i$mean_power, type = "b", 
          col = colors[i], pch = 16)
  }
  
  abline(h = 0.8, col = "red", lty = 2)
  legend("bottomright", legend = levels_ordered,
         col = colors, lty = 1, pch = 16)
  
  return(avg_results)
}
power_results=run_f2_level_power_sim()

noise beta-distribution 



#6.8
run_f2_level_power_sim = function(
    f2_all = seq(0.01, 0.4, by = 0.01),
    sample_sizes = seq(10, 100, by = 10),
    alpha = 0.05,
    n_sim = 1000,
    sd1=1,
    sd2=1.5,
    error_ratio = 0.01,
    beta_shape1 = 2,
    beta_shape2 = 5
) {
  classify_f2 = function(f2) {
    if (f2 >= 0.35) return("Large (f² ≥ 0.35)")
    else if (f2 >= 0.15) return("Medium (0.15 ≤ f² < 0.35)")
    else if (f2 >= 0.02) return("Small (0.02 ≤ f² < 0.15)")
    else return(NA)
  }
  
  results = data.frame()
  
  for (f2 in f2_all) {
    level = classify_f2(f2)
    if (is.na(level)) next
    delta = sqrt(2 * ((sd1^2 + sd2^2)/2) * f2)
    
    for (n in sample_sizes) {
      reject_count = 0
      
      for (i in 1:n_sim) {
        
        error1 = error_ratio * delta * rbeta(1, beta_shape1, beta_shape2)
        error2 = error_ratio * delta * rbeta(1, beta_shape1, beta_shape2)
        
        g1 = rnorm(n, mean = 0 + error1, sd = sd1)
        g2 = rnorm(n, mean = delta + error2, sd = sd2)
        
        test = t.test(g1, g2,)
        if (test$p.value < alpha) {
          reject_count = reject_count + 1
        }
      }
      
      power = reject_count / n_sim
      results = rbind(results, data.frame(
        f2 = f2,
        level = level,
        n = n,
        power = power
      ))
    }
  }
  
  avg_results = aggregate(power ~ level + n, data = results, FUN = mean)
  names(avg_results)[3] = "mean_power"
  
  levels_ordered = c(
    "Small (0.02 ≤ f² < 0.15)",
    "Medium (0.15 ≤ f² < 0.35)",
    "Large (f² ≥ 0.35)"
  )
  colors = rainbow(length(levels_ordered))
  
  plot(NA, xlim = range(sample_sizes), ylim = c(0, 1),
       xlab = "Sample Size per Group",
       ylab = "Average Estimated Power",
       main = paste0("Average Power by Sample Size and f² Level\n(Beta error in [0,1], error ratio = ", error_ratio, ")"))
  
  for (i in seq_along(levels_ordered)) {
    data_i = avg_results[avg_results$level == levels_ordered[i], ]
    lines(data_i$n, data_i$mean_power, type = "b",
          col = colors[i], pch = 16)
  }
  
  abline(h = 0.8, col = "red", lty = 2)
  legend("bottomright", legend = levels_ordered,
         col = colors, lty = 1, pch = 16)
  
  return(avg_results)
}

power_results = run_f2_level_power_sim()
    


set.seed(123)
n = 100
height = rnorm(n, mean = 170, sd = 10)
gender = sample(c("Male", "Female"), n, replace = TRUE)
weight = 50 + 0.5 * height + ifelse(gender == "Male", 10, 0) + rnorm(n, 0, 5)
df = data.frame(height = height, weight = weight, gender = gender)

colors = ifelse(df$gender == "Male", "blue", "red")

plot(df$height, df$weight,
     col = colors,
     pch = 19,
     xlab = "Height (cm)",
     ylab = "Weight (kg)",
     main = "Weight vs Height by Gender")

legend("topleft", legend = c("Male", "Female"),
       col = c("blue", "red"), pch = 19)

model_male = lm(weight ~ height, data = df[df$gender == "Male", ])
abline(model_male, col = "blue", lwd = 2)

model_female = lm(weight ~ height, data = df[df$gender == "Female", ])
abline(model_female, col = "red", lwd = 2)



#power analysis
run_beta_percentage_power_sim = function(
    f2_all = seq(0.01, 0.4, by = 0.01),
    sample_sizes = seq(10, 100, by = 10),
    alpha = 0.05,
    n_sim = 1000,
    base_mu = 0.3,       
    sd_error = 0.05,    
    beta_phi = 50       
) {
  classify_f2 = function(f2) {
    if (f2 >= 0.35) return("Large (f² ≥ 0.35)")
    else if (f2 >= 0.15) return("Medium (0.15 ≤ f² < 0.35)")
    else if (f2 >= 0.02) return("Small (0.02 ≤ f² < 0.15)")
    else return(NA)
  }
  
  results = data.frame()
  
  for (f2 in f2_all) {
    level = classify_f2(f2)
    if (is.na(level)) next

    var_mu = base_mu * (1 - base_mu)  
    delta = sqrt(2 * var_mu * f2)
    mu2 = base_mu + delta

    if (mu2 >= 1 || mu2 <= 0) next
    
    for (n in sample_sizes) {
      reject_count = 0
      
      for (i in 1:n_sim) {
        
        a1 = base_mu * beta_phi
        b1 = (1 - base_mu) * beta_phi
        a2 = mu2 * beta_phi
        b2 = (1 - mu2) * beta_phi
        
        g1_true = rbeta(n, a1, b1)
        g2_true = rbeta(n, a2, b2)
        
        
        g1 = g1_true * (1 + rnorm(n, mean = 0, sd = sd_error))
        g2 = g2_true * (1 + rnorm(n, mean = 0, sd = sd_error))
        
       
        g1 = pmin(pmax(g1, 0), 1)
        g2 = pmin(pmax(g2, 0), 1)
        
        test = t.test(g1, g2)
        if (test$p.value < alpha) {
          reject_count = reject_count + 1
        }
      }
      
      power = reject_count / n_sim
      results = rbind(results, data.frame(
        f2 = f2,
        level = level,
        n = n,
        power = power
      ))
    }
  }
  
  
  avg_results = aggregate(power ~ level + n, data = results, FUN = mean)
  names(avg_results)[3] = "mean_power"
  
  levels_ordered = c(
    "Small (0.02 ≤ f² < 0.15)",
    "Medium (0.15 ≤ f² < 0.35)",
    "Large (f² ≥ 0.35)"
  )
  colors = rainbow(length(levels_ordered))
  
  plot(NA, xlim = range(sample_sizes), ylim = c(0, 1),
       xlab = "Sample Size per Group",
       ylab = "Average Estimated Power",
       main = paste0("Power vs Sample Size\n(Beta-distributed % with multiplicative normal error)"))
  
  for (i in seq_along(levels_ordered)) {
    data_i = avg_results[avg_results$level == levels_ordered[i], ]
    lines(data_i$n, data_i$mean_power, type = "b",
          col = colors[i], pch = 16)
  }
  
  abline(h = 0.8, col = "red", lty = 2)
  legend("bottomright", legend = levels_ordered,
         col = colors, lty = 1, pch = 16)
  
  return(avg_results)
}

power_results = run_beta_percentage_power_sim()








#linear regression
set.seed(123)
n = 100  
gender_levels = c("Male", "Female")
height_means = c(160, 170, 180)
sd_height = 8
sd_error = 5

all_data = data.frame()

for (mu_male in height_means) {
  for (mu_female in height_means) {
    
    
    height_male = rnorm(n, mean = mu_male, sd = sd_height)
    height_female = rnorm(n, mean = mu_female, sd = sd_height)
    gender_male = rep("Male", n)
    gender_female = rep("Female", n)
    weight_male = 50 + 0.5 * height_male + 10 + rnorm(n, 0, sd_error)
    weight_female = 50 + 0.5 * height_female + rnorm(n, 0, sd_error)
    df = data.frame(
      height = c(height_male, height_female),
      weight = c(weight_male, weight_female),
      gender = c(gender_male, gender_female),
      male_height_mean = mu_male,
      female_height_mean = mu_female
    )
    
    all_data = rbind(all_data, df)
  }
}

head(all_data)


model = lm(weight ~ height + gender, data = all_data)
summary(model)

library(ggplot2)

ggplot(all_data, aes(x = height, y = weight, color = gender)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_grid(male_height_mean ~ female_height_mean) +
  labs(title = "Weight vs Height by Gender\nAcross 3×3 Mean Height Combinations",
       x = "Height (cm)", y = "Weight (kg)") +
  theme_minimal()


#6.30
set.seed(123)
n <- 100
gender_levels <- c("Male", "Female")
height_means <- c(160, 170, 180)
sd_height <- 8
sd_weight <- 5
all_data <- data.frame()
for (mu_male in height_means) {
  for (mu_female in height_means) {
    height_male <- rnorm(n, mean = mu_male, sd = sd_height)
    height_female <- rnorm(n, mean = mu_female, sd = sd_height)
    
    gender_male <- rep("Male", n)
    gender_female <- rep("Female", n)
    
    BMI_male <- rnorm(n, mean = 24, sd = 2)
    BMI_female <- rnorm(n, mean = 22, sd = 2)
    
    
    weight_male <- BMI_male * (height_male^2) / 10000 
    + rnorm(n, 0, sd_weight)
    weight_female <- BMI_female * (height_female^2) / 10000 
    + rnorm(n, 0, sd_weight)
    
    df <- data.frame(
      height = c(height_male, height_female),
      BMI = c(BMI_male, BMI_female),
      weight = c(weight_male, weight_female),
      gender = factor(c(gender_male, gender_female)),
      male_height_mean = mu_male,
      female_height_mean = mu_female
    )
    
    all_data <- rbind(all_data, df)
  }
}

model <- lm(weight ~ height * gender + BMI, data = all_data)

summary(model)

all_data$BMI <- all_data$weight / ((all_data$height / 100)^2)

library(ggplot2)

ggplot(all_data, aes(x = height, y = weight, color = gender)) +
  geom_point(alpha = 0.6, aes(size = BMI)) +  
  geom_smooth(method = "lm", se = FALSE) +
  facet_grid(male_height_mean ~ female_height_mean) +  
  labs(
    title = "Weight vs Height by Gender + BMI\nAcross 3×3 Mean Height Combinations",
    x = "Height (cm)",
    y = "Weight (kg)",
    size = "BMI"
  ) +
  theme_minimal()


classify_f2 = function(f2) {
  if (f2 >= 0.35)        "Large (f² ≥ 0.35)"
  else if (f2 >= 0.15)   "Medium (0.15 ≤ f² < 0.35)"
  else if (f2 >= 0.02)   "Small (0.02 ≤ f² < 0.15)"
  else                   NA_character_
}

#
run_regression_f2_power_sim = function(
    f2_all = seq(0.01, 0.40, 0.01),
    sample_sizes = seq(20, 200, 20),
    alpha = 0.05,
    n_sim = 1000,
    sd_height = 8,
    sd_BMI  = 2,
    sd_error = 5
              
) {
  library(mvtnorm)

  out = data.frame()
  coeffs = c()
  
  for (f2_target in f2_all) {
    level = classify_f2(f2_target)
    if (is.na(level)) next     
    
    for (n in sample_sizes) {
      rej = 0                 
      
      
      for (i in seq_len(n_sim)) {
       
      
        gender = factor(sample(c("Male", "Female"), n, TRUE))
        x_gender = as.numeric(gender == "Female")        
        height = rnorm(n, 170 - 10 * x_gender, sd = sd_height)
        BMI = rnorm(n, 23 - 1 * x_gender,  sd = sd_BMI)
       
        Z = height * x_gender                   
        beta4 = sqrt(f2_target * sd_error^2 / var(Z))   
        y = 60 +
          0.5 * height +
          8   * x_gender +
          1.6 * BMI +
          beta4 * Z +                             
          rnorm(n, 0, sd_error)
        
        
        full = lm(y ~ height * gender + BMI)
        
        reduced = update(full, . ~ . - height:gender)
        
        f2_1=(summary(full)$r.squared- summary(reduced)$r.squared)/(1-summary(full)$r.squared)
        
        p_val = anova(reduced, full)$`Pr(>F)`[2]
        if (!is.na(p_val) && p_val < alpha) rej <- rej + 1
        
        coeff = summary(full)$coeff[-1, c(2, 4)]
        coeff = cbind(coeff, beta4, n, f2_1, f2_target)
        coeffs = rbind(coeffs, coeff)
      }
      
      power = rej / n_sim
      out = rbind(out, data.frame(
        f2_target = f2_target, level = level,
        n = n, power = power))
    }
  }
  
  library(dplyr)
  out_mean = out %>% group_by(level, n) %>% 
    summarise(mean_power = mean(power), .groups = "drop")
  
  return(list(out_mean, coeffs,f2_1))
}


set.seed(42)
res = run_regression_f2_power_sim(
  f2_all = c(0.02, 0.15, 0.35),  
  sample_sizes = seq(30, 180, 30),
  n_sim = 10                  
)

library(ggplot2)
ggplot(res, aes(n, mean_power, color = level)) +
  geom_line() + geom_point() +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "red") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = "Sample size per group",
       y = "Monte-Carlo Power",
       title = "Power curves for height×gender interaction\nin multiple regression") +
  theme_minimal()




Sigma_x <- matrix(c(sd_height^2,  0.4*sd_height*sd_BMI,
                    0.4*sd_height*sd_BMI,  sd_BMI^2), 2, 2)

xy <- mvrnorm(n, mu = c(170 - 10*x_gender, 23 - 1*x_gender), Sigma = Sigma_x)
height <- xy[,1]
BMI    <- xy[,2]


res[[3]]
head(res[[2]])
ce=res[[2]]
int = ce[which(row.names(ce) == 'height:genderMale'), ]
length(which(int[,2] < 0.05))
head(int)
table(int[, c('beta4', 'n')])
full = lm(y ~ height * gender + BMI)
reduced = update(full, . ~ . - height:gender)
f2_1=(full$rsquared - reduced$rsquared)/(1-full$rsquared)
f2_1




############################################################################
##  Monte‑Carlo power curve for Height × Gender interaction
##  – height & BMI jointly sampled via multivariate normal (mvtnorm)
############################################################################
library(mvtnorm)   # for rmvnorm
library(dplyr)
library(ggplot2)

## ───────────────── helper: classify f² size ─────────────────────────────
classify_f2 <- function(f2){
  cut(f2,
      breaks = c(-Inf, .02, .15, .35,  Inf),
      labels = c("small", "medium", "large", "huge"),
      right  = FALSE)
}

## ───────────────── main simulation function ─────────────────────────────
run_regression_f2_power_sim <- function(
    f2_all       = seq(0.01, 0.40, 0.01),   # target effect sizes
    sample_sizes = seq(20, 200, 20),        # per‑group n
    alpha        = 0.05,
    n_sim        = 1000,
    sd_height    = 8,
    sd_BMI       = 2,
    rho_hBMI     = 0.30,        # ρ between Height & BMI
    sd_error     = 5
){
  ## pre‑build covariance matrix for (height, BMI)
  Sigma_X <- matrix(c(sd_height^2,
                      rho_hBMI*sd_height*sd_BMI,
                      rho_hBMI*sd_height*sd_BMI,
                      sd_BMI^2), 2, 2, byrow = TRUE)
  
  power_tbl <- coeff_tbl <- NULL
  
  for(f2_target in f2_all){
    level <- classify_f2(f2_target)
    if(is.na(level)) next
    
    for(n in sample_sizes){
      rej <- 0      # rejection counter
      
      for(rep in seq_len(n_sim)){
        ## ---------- generate predictors jointly ------------
        gender    <- factor(sample(c("Male","Female"), n, TRUE))
        x_gender  <- as.numeric(gender == "Female")
        
        ## Draw (height, BMI) as N_2( μ_g , Σ )
        mu_mat <- cbind(170 - 10*x_gender,   # mean height
                        23  -  1*x_gender)   # mean BMI
        Xpair  <- rmvnorm(n, mean = c(0,0), sigma = Sigma_X) + mu_mat
        height <- Xpair[,1]
        BMI    <- Xpair[,2]
        
        ## ---------- construct response ---------------------
        Z      <- height * x_gender
        beta4  <- sqrt(f2_target * sd_error^2 / var(Z))  # force target f²
        
        y <- 60 +
          0.5*height +
          8  *x_gender +
          1.6*BMI +
          beta4*Z +
          rnorm(n, 0, sd_error)
        
        ## ---------- fit full & reduced models --------------
        full_mod    <- lm(y ~ height*gender + BMI)
        reduced_mod <- update(full_mod, . ~ . - height:gender)
        
        ## Cohen f² check (optional, store for debug)
        f2_emp <- (summary(full_mod)$r.squared -
                     summary(reduced_mod)$r.squared) /
          (1 - summary(full_mod)$r.squared)
        
        ## Likelihood‑ratio / partial‑F p‑value
        p_val <- anova(reduced_mod, full_mod)$`Pr(>F)`[2]
        if(!is.na(p_val) && p_val < alpha) rej <- rej + 1
        
        ## store coefficients’ s.e. & p for illustration
        cf <- summary(full_mod)$coeff[-1, c(2,4)]           # SE & p
        coeff_tbl <- rbind(coeff_tbl,
                           cbind(cf,
                                 beta4 = beta4,
                                 n     = n,
                                 f2_emp= f2_emp,
                                 f2_tar= f2_target))
      } # rep
      
      power_tbl <- rbind(power_tbl,
                         data.frame(f2_target = f2_target,
                                    level      = level,
                                    n          = n,
                                    power      = rej/n_sim))
    } # n
  } # f2
  
  ## average across repetitions (already one per cell if n_sim large)
  power_mean <- power_tbl %>%
    group_by(level, n) %>%
    summarise(mean_power = mean(power), .groups = "drop")
  
  list(power_table = power_mean,
       coeff_table = coeff_tbl)
}

############################################################################
##  Run a small grid & plot
############################################################################
set.seed(42)
res <- run_regression_f2_power_sim(
  f2_all       = c(0.02, 0.15, 0.35),   # small / medium / large
  sample_sizes = seq(30, 180, 30),
  n_sim        = 500                    # ↓调大更平滑，演示先 500
)

power_df <- res$power_table

ggplot(res$power_table,
       aes(x = n, y = mean_power,
           colour = level, group = level)) +
  geom_line(size = 0.9) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0.80, linetype = 2, colour = "red") +
  scale_color_brewer(palette = "Dark2",
                     name = "Effect size\n(Cohen f²)") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  labs(title = "Power curves for Height × Gender interaction\nin multiple regression",
       x = "Sample size per group (n)",
       y = "Monte-Carlo power") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")
                     

classify_f2 = function(f2){
  cut(f2,
      breaks = c(-Inf, .02, .15, .35,  Inf),
      labels = c("small", "medium", "large", "huge"),
      right  = FALSE)
}
mod_reduced <- lm(y ~ height + gender + BMI, data = pilot_dat)
sigma2_e    <- summary(mod_reduced)$sigma^2     

Z          <- with(pilot_dat, height * as.numeric(gender == "Female"))
Z_res      <- lm(Z ~ height + gender + BMI, data = pilot_dat)$residuals
var_Z_res  <- var(Z_res)
f2_grid <- seq(0.01, 0.40, by = 0.01)

beta4_grid <- sapply(f2_grid, function(f2){
  delta_R2 <- f2 / (1 + f2)          
  sqrt(delta_R2 / (1 - delta_R2) * sigma2_e / var_Z_res)
})

data.frame(f2 = f2_grid,
           beta4_needed = round(beta4_grid, 4))






####
packages = c("mvtnorm", "dplyr", "ggplot2")
to_install = setdiff(packages, rownames(installed.packages()))
if(length(to_install)) install.packages(to_install, repos = "https://cloud.r-project.org")
lapply(packages, library, character.only = TRUE)

classify_f2 = function(f2) {
  if (f2 >= 0.35)        "Large (f² ≥ 0.35)"
  else if (f2 >= 0.15)   "Medium (0.15 ≤ f² < 0.35)"
  else if (f2 >= 0.02)   "Small (0.02 ≤ f² < 0.15)"
  else                   NA_character_
}


run_regression_f2_power_sim = function(
    f2_all       = c(0.02, 0.15, 0.35),   
    sample_sizes = seq(5, 300, 30),     
    alpha        = 0.05,
    n_sim        = 1000,
    sd_height    = 8,
    sd_BMI       = 2,
    rho_hBMI     = 0.30,   
    sd_error     = 5,
    seed         = 42){
  
  set.seed(2025)
  
  
  Sigma_X = matrix(c(sd_height^2,
                      rho_hBMI * sd_height * sd_BMI,
                      rho_hBMI * sd_height * sd_BMI,
                      sd_BMI^2), 2, 2, byrow = TRUE)
  
  power_tbl  = list()  
  coeff_save = list()   
  
  for(f2_target in f2_all){
    level = classify_f2(f2_target)
    
    for(n in sample_sizes){
      N_tot = 2L * n                       
      rej   = 0L                          
      
      for(rep in seq_len(n_sim)){
      
        gender = factor(rep(c("Male","Female"), each = n))
        x_gender = as.numeric(gender == "Female")
        
        
        mu_mat = cbind(170 - 10 * x_gender,     
                        23  -  1 * x_gender)     
        Xpair = rmvnorm(N_tot, mean = c(0, 0), sigma = Sigma_X) + mu_mat
        height = Xpair[, 1]
        BMI = Xpair[, 2]
        
        
        Z = height * x_gender
        
        sigma_Zres = var(lm(Z ~ height + gender + BMI)$residuals)
        delta_R2 = f2_target / (1 + f2_target)
        beta4 = sqrt(delta_R2 / (1 - delta_R2) * sd_error^2 / sigma_Zres)
        
        
        y = 60 +
          0.5 * height +
          8   * x_gender +
          1.6 * BMI +
          beta4 * Z +
          rnorm(N_tot, 0, sd_error)
        

        full_mod = lm(y ~ height*gender + BMI)
        reduced_mod = update(full_mod, . ~ . - height:gender)
        
        p_val = anova(reduced_mod, full_mod)$`Pr(>F)`[2]
        if(!is.na(p_val) && p_val < alpha) rej <- rej + 1
        
        
        if(rep == 1){           
          f2_emp <- (summary(full_mod)$r.squared -
                       summary(reduced_mod)$r.squared) /
            (1 - summary(full_mod)$r.squared)
          coeff_save[[length(coeff_save)+1L]] <-
            data.frame(n        = n,
                       f2_tar   = f2_target,
                       f2_emp   = f2_emp,
                       beta4    = beta4,
                       t(coef(full_mod)))
        }
      } 
      
      power_tbl[[length(power_tbl)+1L]] =
        data.frame(level = level,
                   f2_target = f2_target,
          
                   n = n,
                   power = rej / n_sim)
    } 
  } 
  
  power_df  = do.call(rbind, power_tbl)
  coeff_df  = do.call(rbind, coeff_save)
  list(power_table = power_df,
       coeff_table = coeff_df)
}


plot_power_curve = function(power_df){
  ggplot(power_df,
         aes(x = n, y = power,
             colour = level, group = level)) +
    geom_line(size = 1) +
    geom_point(size = 2) +
    geom_hline(yintercept = 0.80, linetype = 2,
               colour = "red", size = 0.8) +
    scale_color_brewer(palette = "Dark2",
                       name = "Effect size\n(Cohen f²)") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
    labs(title = "Power curves for Height × Gender interaction\nin multiple regression",
         x = "Sample size per gender (n)",
         y = "Monte‑Carlo power") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top")
}


res = run_regression_f2_power_sim(
  f2_all = c(0.02,0.15, 0.35),     
  sample_sizes = seq(10, 300, 60),   
  n_sim = 1000,               
  sd_error = 4,                  
  seed = 123)

print(res$power_table)
print(res$coeff_table)
plot_power_curve(res$power_table)
head(res)
res$coeff_table








####### multi
packages = c("mvtnorm", "dplyr", "ggplot2", "tidyr")
to_install = setdiff(packages, rownames(installed.packages()))
if(length(to_install)) install.packages(to_install, repos = "https://cloud.r-project.org")
lapply(packages, library, character.only = TRUE)


classify_f2 = function(f2){
  if      (f2 >= 0.35) "Large (f² ≥ 0.35)"
  else if (f2 >= 0.15) "Medium (0.15 ≤ f² < 0.35)"
  else if (f2 >= 0.02) "Small (0.02 ≤ f² < 0.15)"
  else                 NA_character_
}


run_coef_power_sim = function(
    f2_all = c(0.02, 0.15, 0.35),   
    sample_sizes = seq(10, 300, 60),      
    alpha = 0.05,                  
    n_sim = 1000,                  
    sd_x1 = 1,                     
    sd_x2 = 1,                     
    rho_x1x2 = 0.30,                  
    sd_error = 1,                     
    b1 = 0.5,                   
    b2 = 0.5,                 
    seed = 42){                   
  
  set.seed(2025)
  
 
  Sigma_X = matrix(c(sd_x1^2,
                      rho_x1x2*sd_x1*sd_x2,
                      rho_x1x2*sd_x1*sd_x2,
                      sd_x2^2), 2, 2, byrow = TRUE)
  
  power_lst = list()
  f2sum_lst = list()
  
  for(f2_tar in f2_all){
    level = classify_f2(f2_tar)
    
    for(n in sample_sizes){
      
      rej = c(x1 = 0L, x2 = 0L, `x1:x2` = 0L)
      f2_sum = 0  
      
      for(rep in seq_len(n_sim)){
        
        X = rmvnorm(n, mean = c(0, 0), sigma = Sigma_X)
        x1 = X[, 1]
        x2 = X[, 2]
        X12 = x1 * x2
        
        
        sigma_Zres = var(lm(X12 ~ x1 + x2)$residuals)   
        
        delta_R2 = f2_tar / (1 + f2_tar)              
        b3 = sqrt(delta_R2 / (1 - delta_R2) * sd_error^2 / sigma_Zres)
        
       
        y = 0 + b1*x1 + b2*x2 + b3*X12 + rnorm(n, 0, sd_error)
        
        
        full_mod = lm(y ~ x1 * x2)
        reduced_mod = lm(y ~ x1 + x2)
        coef_pvals = summary(full_mod)$coefficients[, "Pr(>|t|)"]
        
        rej["x1"] = rej["x1"] + (coef_pvals["x1"] < alpha)
        rej["x2"] = rej["x2"] + (coef_pvals["x2"] < alpha)
        rej["x1:x2"] = rej["x1:x2"]  + (coef_pvals["x1:x2"]  < alpha)
        
        
        R2_full = summary(full_mod)$r.squared
        R2_red  = summary(reduced_mod)$r.squared
        f2_sum  = f2_sum + (R2_full - R2_red)/(1 - R2_full)
      } 
      
      
      power_this = rej / n_sim
      f2_emp_avg = f2_sum / n_sim
      
      power_lst[[length(power_lst)+1]] = 
        data.frame(term = names(power_this),
                   power = as.numeric(power_this),
                   n = n,
                   f2_emp = f2_emp_avg,
                   level = level,
                   stringsAsFactors = FALSE)
      
      f2sum_lst[[length(f2sum_lst)+1]] =
        data.frame(f2_target = f2_tar,
                   n = n,
                   f2_emp = f2_emp_avg)
    } 
  } 
  
  list(power_table = bind_rows(power_lst),
       f2_summary  = bind_rows(f2sum_lst))
}


plot_power_curve = function(power_df){
  ggplot(power_df,
         aes(x = n, y = power, colour = term, group = term)) +
    geom_line(size = 1) +
    geom_point(size = 2) +
    geom_hline(yintercept = 0.80, linetype = 2) +
    facet_wrap(~ level, nrow = 1) +
    scale_colour_brewer(palette = "Dark2",
                        name = "Predictor") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
    labs(title = "Power curves by empirical f² level",
         x = "Sample size (n)",
         y = "Monte-Carlo power") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top")
}


res = run_coef_power_sim(
  f2_all = c(0.02, 0.15, 0.35),
  sample_sizes = seq(10, 300, 60),
  n_sim = 1000,
  sd_error  = 4,
  seed = 123
)

head(res$power_table)
head(res$f2_summary)

plot_power_curve(res$power_table)



#####
pkgs = c("mvtnorm", "dplyr", "tidyr", "ggplot2")
to_add = setdiff(pkgs, rownames(installed.packages()))
if (length(to_add))
  install.packages(to_add, repos = "https://cloud.r-project.org")
lapply(pkgs, library, character.only = TRUE)


classify_f2 = function(f2){
  if      (f2 >= 0.35) "Large (f² ≥ 0.35)"
  else if (f2 >= 0.15) "Medium (0.15 ≤ f² < 0.35)"
  else if (f2 >= 0.02) "Small (0.02 ≤ f² < 0.15)"
  else                 NA_character_
}


run_term_power_sim = function(f2_all = c(0.02, 0.15, 0.35),
                               sample_sizes = seq(10, 300, 60),
                               alpha = 0.05,
                               n_sim = 1000,
                               sd_x1 = 1,
                               sd_x2 = 1,
                               rho_x1x2 = 0.30,
                               sd_error = 1,
                               b1 = 0.5,
                               b2 = 0.5,
                               terms_to_test= c("x1", "x2", "x1:x2"),
                               seed = 2025){
  set.seed(seed)
  

  Sigma_X = matrix(c(sd_x1^2,
                      rho_x1x2*sd_x1*sd_x2,
                      rho_x1x2*sd_x1*sd_x2,
                      sd_x2^2), 2, 2, byrow = TRUE)
  
  power_ls = list()
  f2_ls = list()
  
  for (f2_tar in f2_all){
    lvl = classify_f2(f2_tar)
    
    for (n in sample_sizes){

      rej = setNames(numeric(length(terms_to_test)), terms_to_test)
      f2_sum = 0   
      
      for (rep in seq_len(n_sim)){
       
        X = mvtnorm::rmvnorm(n, mean = c(0,0), sigma = Sigma_X)
        x1 = X[,1]
        x2 = X[,2]
        X12 = x1*x2
        

        sigma_Zres = var(lm(X12 ~ x1 + x2)$residuals)
        delta_R2 = f2_tar/(1 + f2_tar)
        b3 = sqrt(delta_R2/(1 - delta_R2) * sd_error^2 / sigma_Zres)
        
        y = 0 + b1*x1 + b2*x2 + b3*X12 + rnorm(n,0,sd_error)
        
       
        full_mod = lm(y ~ x1 * x2)

        for (trm in terms_to_test){
          reduced_formula = switch(trm,
                                    "x1" = y ~ x2 + x1:x2,
                                    "x2" = y ~ x1 + x1:x2,
                                    "x1:x2" = y ~ x1 + x2)
          p_val = anova(full_mod, lm(reduced_formula))$`Pr(>F)`[2]
          rej[trm] = rej[trm] + (p_val < alpha)
        }

        R2_full = summary(full_mod)$r.squared
        R2_red = summary(lm(y ~ x1 + x2))$r.squared 
        f2_sum = f2_sum + (R2_full - R2_red)/(1 - R2_full)
      }
      
      power_ls[[length(power_ls)+1]] =
        data.frame(term = names(rej),
                   power  = rej / n_sim,
                   n  = n,
                   f2_emp = f2_sum/n_sim,
                   level  = lvl)
      
      f2_ls[[length(f2_ls)+1]] =
        data.frame(f2_target = f2_tar,
                   n  = n,
                   f2_emp = f2_sum/n_sim)
    }
  }
  
  list(power_table = dplyr::bind_rows(power_ls),
       f2_summary = dplyr::bind_rows(f2_ls))
}


plot_power_curve = function(power_df){
  ggplot(power_df,
         aes(x = n, y = power, colour = term, group = term)) +
    geom_line(size = 1) +
    geom_point(size = 2) +
    geom_hline(yintercept = 0.80, linetype = 2) +
    facet_wrap(~ level, nrow = 1) +
    scale_colour_brewer(palette = "Dark2", name = "Term tested") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0,1,0.1)) +
    labs(title = "Monte-Carlo power for each term (partial-F test)",
         x = "Sample size",
         y = "Power (rejection rate)") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top")
}


res = run_term_power_sim(
  f2_all = c(0.02, 0.15, 0.35),
  sample_sizes = seq(10, 300, 60),
  n_sim = 1000,
  sd_error = 4,
  seed = 123
)

head(res$power_table)
head(res$f2_summary)

plot_power_curve(res$power_table)
