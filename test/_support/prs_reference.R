# Run with Rscript to reproduce the PRS regression reference values.
i <- 1:60
x <- (i * 17) %% 61
age <- (i * 13) %% 31
height <- 80 + 2 * x + age + ((i * 7) %% 19)
case <- as.integer(((i * 11) %% 29 + x / 7) > 18)
auc <- function(y, p) mean(outer(p[y == 1], p[y == 0], ">") + 0.5 * outer(p[y == 1], p[y == 0], "=="))
r2 <- function(m) (1-exp((deviance(m)-m$null.deviance)/length(i))) / (1-exp(-m$null.deviance/length(i)))
q <- lm(height ~ age + x)
b <- glm(case ~ age + x, family=binomial())
b0 <- glm(case ~ age, family=binomial())
options(digits=16)
print(c(beta=coef(q)["x"], confint(q)["x",], delta_r2=summary(q)$r.squared-summary(lm(height~age))$r.squared))
print(c(OR=exp(coef(b)["x"]), exp(confint.default(b)["x",]), delta_r2=r2(b)-r2(b0),
        auc_null=auc(case, fitted(b0)), auc_full=auc(case, fitted(b))))

# Lee et al. (2012), equation 15 with an ascertained sample.
y <- c(1, 0, 1, 0)
obs <- summary(lm(y ~ seq_along(y)))$r.squared
K <- 0.1
P <- mean(y)
t <- qnorm(1-K)
i <- dnorm(t)/K
C <- ((1-K)/i)^2 / (P*(1-P))
a <- i*(P-K)/(1-K)
print(c(liability_r2=C*obs/(1+C*obs*a*(a-t))))

# Adjusted contrasts with tied boundary values and a middle reference group.
i <- 1:60
x <- i %/% 2
age <- (i*7) %% 13
case <- as.integer((i*11) %% 23 > 11)
y <- 20 + 1.4*x + .3*age + (i*5) %% 9
y[4] <- NA
cuts <- quantile(x, c(0, .1, .9, 1), type=7)
g <- relevel(cut(x, cuts, right=TRUE, include.lowest=TRUE), ref=2)
q <- lm(y ~ age + g)
b <- glm(case ~ age + g, family=binomial())
print(cuts)
print(table(g, case))
print(cbind(coef(q), confint(q))[3:4, ])
print(exp(cbind(coef(b), confint.default(b)))[3:4, ])
