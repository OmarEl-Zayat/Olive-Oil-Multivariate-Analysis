# 1. Libraries and Read the data
library(psych)
# The older version of the MVN package is required for this code to run
library(MVN)
library(caret)
library(biotools)
library(GGally)
library(ggcorrplot)
library(ggplot2)
library(dplyr)
library(factoextra)
library(MASS)

data <- read.csv(file.choose())

data <- data[, c("region", "palmitic", "palmitoleic", "stearic", "oleic",
                 "linoleic", "linolenic", "arachidic", "eicosenoic", "area")]

# 2. Data Pre-processing & Cleaning
# Changing the type of Variables
str(data)
data$region <- factor(data$region)
data$area <- factor(data$area)
# Missing values
sum(is.na(data))
colSums(is.na(data))
sum(duplicated(data))
# Outliers
data.q <- data[, 2:9]
mean.q <- colMeans(data.q)
var.q <- var(data.q)
distance <- mahalanobis(data.q, mean.q, var.q)
p <- 1 - pchisq(distance, df = 8)
sum(p < 0.05)
data <- data[p >= 0.05, ]
data.q <- data[, 2:9]
dim(data)

# 3. Descriptive Statistics
names(data)
head(data)
describe(data)
data %>% group_by(region) %>% summarise_at(vars(palmitic:eicosenoic), mean)

plots <- list()

means <- data %>% group_by(region) %>% summarise_at(vars(palmitic:eicosenoic), mean)
par(mfrow = c(1, 3), mar = c(3, 3, 2, 1))
for (i in c(5, 6, 3)) barplot(means[[i]], names.arg = c("North", "Sardinia", "South"),
                              main = names(means)[i], ylab = "Mean (% of total fatty acids)",
                              col = "green3")
par(mfrow = c(1, 1))
plots[[length(plots) + 1]] <- recordPlot()

par(mfrow = c(3, 3), mar = c(2, 2, 1.5, 0.5))
for (i in 1:8) {
  hist(data.q[, i], main = names(data.q)[i], xlab = names(data.q)[i], col = "green3")
}
par(mfrow = c(1, 1))
plots[[length(plots) + 1]] <- recordPlot()

par(mfrow = c(3, 3), mar = c(2, 2, 1.5, 0.5))
for (i in 1:8) {
  boxplot(data.q[, i] ~ data$region, main = names(data.q)[i], ylab = names(data.q)[i],
          col = c("darkgreen", "green3", "red3"))
}
par(mfrow = c(1, 1))
plots[[length(plots) + 1]] <- recordPlot()

ggpairs(data[, 2:9])
plots[[length(plots) + 1]] <- recordPlot()

c <- cor(data.q)
par(mfrow = c(1, 1))
ggcorrplot(c)
plots[[length(plots) + 1]] <- recordPlot()

# PCA
pca_olive <- prcomp(data.q, center = TRUE, scale. = TRUE)
summary(pca_olive)
pca_olive$rotation

par(mfrow = c(1, 1))
screeplot(pca_olive, type = "lines", main = "Scree Plot")
plots[[length(plots) + 1]] <- recordPlot()

pca.data <- data.frame(pca_olive$x)
pca.data$region <- data$region
par(mfrow = c(1, 1))
print(ggplot(pca.data, aes(PC1, PC2, color = region)) +
  geom_point(size = 2) +
  labs(title = "PCA of Olive Oil Dataset",
       x = "Principal Component 1", y = "Principal Component 2") +
  theme_minimal())
plots[[length(plots) + 1]] <- recordPlot()

# 4. Testing Assumptions
par(mfrow = c(1, 1))
result <- mvn(data.q, subset = NULL, mvnTest = "mardia", univariateTest = "SW",
              univariatePlot = "qq", multivariatePlot = "qq",
              multivariateOutlierMethod = "quan", bc = FALSE,
              showOutliers = TRUE, showNewData = TRUE)
result$multivariateNormality
result$univariateNormality
result$Descriptives
plots[[length(plots) + 1]] <- recordPlot()

data.new <- result$newData
par(mfrow = c(1, 1))
result.new <- mvn(data.new, mvnTest = "mardia", univariateTest = "SW")

boxM(data.q, data$region)

# 5. Treating the Violations (Box-Cox)
data.bc <- data.q + 0.01
par(mfrow = c(1, 1))
result.bc <- mvn(data.bc, mvnTest = "mardia", bc = TRUE)
result.bc$BoxCoxPowerTransformation

transformed <- data.q
for (i in 1:8) {
  bc <- BoxCoxTrans(data.q[, i] + 0.01)
  transformed[, i] <- predict(bc, data.q[, i] + 0.01)
}
par(mfrow = c(1, 1))
mvn(transformed, mvnTest = "mardia", univariateTest = "SW")

# 6. Question 1: Do olive oils from the three regions actually differ in their chemistry, or is any difference just chance?
# H0: the mean vector of the eight fatty acids is the same in the three regions
# H1: at least one region has a different mean vector
par(mfrow = c(1, 1))
mvn(data[, 1:9], subset = "region", mvnTest = "mardia", univariateTest = "SW")

hotelling.large <- function(x1, x2) {
  n1 = nrow(x1)
  n2 = nrow(x2)
  xbar1 = colMeans(x1); xbar2 = colMeans(x2); d = xbar1 - xbar2
  s1 = cov(x1); s2 = cov(x2); s = (1/n1)*s1 + (1/n2)*s2
  test = t(d) %*% solve(s) %*% d
  c(test = test, df = ncol(x1), p.value = 1 - pchisq(test, df = ncol(x1)))
}

hotelling.large(data.q[data$region == "Northern Italy", ], data.q[data$region == "Sardinia", ])
hotelling.large(data.q[data$region == "Northern Italy", ], data.q[data$region == "Southern Italy", ])
hotelling.large(data.q[data$region == "Sardinia", ], data.q[data$region == "Southern Italy", ])
qchisq(0.95, df = 8)

# 7. Question 2: Can the region of an oil be predicted from its eight fatty acids, and which acids carry the separation?
# Means (Question 1) and covariance matrices (Section 4) are not equal, so discriminant analysis applies
lda_model <- lda(data$region ~ data$palmitic + data$palmitoleic + data$stearic + data$oleic +
                   data$linoleic + data$linolenic + data$arachidic + data$eicosenoic, CV = TRUE)
table(lda_model$class, data$region)
mean(lda_model$class == data$region)

lda_fit <- lda(data$region ~ data$palmitic + data$palmitoleic + data$stearic + data$oleic +
                 data$linoleic + data$linolenic + data$arachidic + data$eicosenoic)
lda_fit
par(mfrow = c(1, 1))
plot(lda_fit)
plots[[length(plots) + 1]] <- recordPlot()

lda.data <- data.frame(predict(lda_fit)$x, region = data$region)
print(ggplot(lda.data, aes(LD1, LD2, color = region)) +
  geom_point(size = 2) +
  labs(title = "Discriminant functions of the eight fatty acids", x = "LD1", y = "LD2") +
  theme_minimal())
plots[[length(plots) + 1]] <- recordPlot()

qda_model <- qda(data$region ~ data$palmitic + data$palmitoleic + data$stearic + data$oleic +
                   data$linoleic + data$linolenic + data$arachidic + data$eicosenoic, CV = TRUE)
table(qda_model$class, data$region)
mean(qda_model$class == data$region)

# Standardized coefficients
scale.data <- as.data.frame(scale(data[, 2:9]))
lda_scale <- lda(data$region ~ scale.data$palmitic + scale.data$palmitoleic + scale.data$stearic +
                   scale.data$oleic + scale.data$linoleic + scale.data$linolenic +
                   scale.data$arachidic + scale.data$eicosenoic)
lda_scale

# 8. Question 3: Can the region of an oil be told from its chemistry alone?
data.scaled <- scale(data.q)
d <- dist(data.scaled, method = "euclidean")
fit <- hclust(d, method = "ward.D")
par(mfrow = c(1, 1))
plot(fit, ylim = c(-40, max(fit$height)))
clusters <- rect.hclust(fit, k = 3, border = "red")
types <- c("Northern Italy" = "Northern type", "Sardinia" = "Sardinian type",
           "Southern Italy" = "Southern type")
for (i in 1:3) text(mean(match(clusters[[i]], fit$order)), -25,
                    types[names(which.max(table(data$region[clusters[[i]]])))])
plots[[length(plots) + 1]] <- recordPlot()

groups <- cutree(fit, k = 3)
table(groups, data$region)

data$groups <- groups
data %>% group_by(groups) %>% summarise_at(vars(palmitic:eicosenoic), mean)

par(mfrow = c(1, 1))
print(fviz_nbclust(data.scaled, FUN = hcut, method = "wss", hc_method = "ward.D", k.max = 10) +
  labs(title = "Elbow Plot - Agglomerative Clustering (Ward)") +
  theme_minimal())
plots[[length(plots) + 1]] <- recordPlot()

par(mfrow = c(1, 1))
print(fviz_nbclust(data.scaled, kmeans, method = "wss"))
plots[[length(plots) + 1]] <- recordPlot()

result.kmeans <- kmeans(data.scaled, centers = 3, nstart = 25)
result.kmeans
table(result.kmeans$cluster, data$region)

# 9. Save every plot in one file
pdf("all_plots.pdf", width = 10, height = 7)
for (pl in plots) replayPlot(pl)
dev.off()
