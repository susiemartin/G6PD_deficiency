# Script to run G6PD diagnostic age project analysis in the UK Biobank
# 20 August 2024

# Load and install required packages
install.packages("effsize")
install.packages("lsr")
install.packages("rstatix")
install.packages("metafor")
packageurl <- "https://cran.r-project.org/src/contrib/Archive/metafor/metafor_4.6-0.tar.gz"
install.packages(packageurl, repos = NULL, type = "source")
install.packages("patchwork")
install.packages("QDiabetes")
install.packages("MatchIt")
install.packages("showtext")
library(stringr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(effsize)
library(lsr)
library(rstatix)
library(metafor)
library(patchwork)
library(gridExtra)
library(QDiabetes)
library(MatchIt)
library(showtext)

cbPalette <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

system("dx cd #####")

## Read in genetic data

# Read in PLINK G6PD variant genotyping results file
system("dx download /#####/var_plink_chrX_genotype.txt")
gendata <- read.table(paste0("var_plink_chrX_genotype.txt"), header = TRUE, stringsAsFactors = FALSE)
gendata <- gendata[, -which(names(gendata) %in% c("FID", "PAT", "MAT", "SEX", "PHENOTYPE"))]
colnames(gendata)[colnames(gendata) == "IID"] <- "ID"

## Read in phenotype data to merge together

system("dx download G6PD_phenotype_data.txt")
phenodata <- read.csv("G6PD_phenotype_data.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

alldata <- merge(gendata, phenodata, by.x = "ID", by.y = "Participant.ID")

colnames(alldata)[colnames(alldata) == "X23.154534419.G.A_A"] <- "23:154534419:G:A"
colnames(alldata)[colnames(alldata) == "X23.154536002.C.T_T"] <- "23:154536002:C:T"

# Remove any IDs without self-reported ethnic group
alldata <- alldata[!is.na(alldata$ethnic_group),]

# Exclude all men with genotypes of 1 (heterozygous) for either X-chr variant - as either Klinefelter syndrome or error
ksids <- unique(alldata[alldata$Sex == "Male" &
                          ((!is.na(alldata$`23:154536002:C:T`) & alldata$`23:154536002:C:T` == 1) | (!is.na(alldata$`23:154534419:G:A`) & alldata$`23:154534419:G:A` == 1)),]$ID)
length(ksids)
alldata <- alldata[!(alldata$ID %in% ksids),]

# Set to missing any uncorrected HbA1c measures > 184 mmol/mol (maximum detectable value)
alldata[!is.na(alldata$HbA1c) & alldata$HbA1c > 184,]$HbA1c <- NA

# Apply UK Biobank HbA1c correction (from Young et al. (2022))
alldata$uncorrected_HbA1c <- alldata$HbA1c
alldata$HbA1c <- (0.9696*alldata$HbA1c) + 3.3595

## Generate summary characteristics of UK Biobank cohort

length(unique(alldata$ID))

length(unique(alldata[alldata$Sex == "Male",]$ID))
length(unique(alldata[alldata$Sex == "Female",]$ID))

length(unique(alldata[alldata$ethnic_group == "White",]$ID))
length(unique(alldata[alldata$ethnic_group == "Black",]$ID))
length(unique(alldata[alldata$ethnic_group == "Asian",]$ID))
length(unique(alldata[alldata$ethnic_group == "Mixed",]$ID))
length(unique(alldata[alldata$ethnic_group == "Other",]$ID))

mean(alldata$age, na.rm = TRUE)
sd(alldata$age, na.rm = TRUE)

mean(alldata$BMI, na.rm = TRUE)
sd(alldata$BMI, na.rm = TRUE)

mean(alldata$HbA1c, na.rm = TRUE)
sd(alldata$HbA1c, na.rm = TRUE)

mean(alldata$Glucose, na.rm = TRUE)
sd(alldata$Glucose, na.rm = TRUE)

mean(alldata$Fasting, na.rm = TRUE)
sd(alldata$Fasting, na.rm = TRUE)

length(unique(alldata[alldata$Fasting >= 3,]$ID))
length(unique(alldata[alldata$Fasting >= 3,]$ID))/length(unique(alldata$ID))*100

for (i in unique(alldata$ethnic_group)) {
  print(i)
  subdata <- alldata[alldata$ethnic_group == i,]
  
  print(mean(subdata$HbA1c, na.rm = TRUE))
  print(sd(subdata$HbA1c, na.rm = TRUE))
  
  print(mean(subdata$Glucose, na.rm = TRUE))
  print(sd(subdata$Glucose, na.rm = TRUE))
  
  print(mean(subdata$Fasting, na.rm = TRUE))
  print(sd(subdata$Fasting, na.rm = TRUE))
}

length(unique(alldata[alldata$G6PD == 1,]$ID))
length(unique(alldata[alldata$G6PD == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$diabetes_strict_prev == 1 | alldata$diabetes_strict_inc == 1,]$ID))
length(unique(alldata[alldata$diabetes_strict_prev == 1 | alldata$diabetes_strict_inc == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$ret_HES_self == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$ret_HES_self == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$DKD_HES_self == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$DKD_HES_self == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$neur_HES_self == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$neur_HES_self == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$CV_death == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$CV_death == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$MI_HES_self == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$MI_HES_self == 1,]$ID))/length(unique(alldata$ID))*100

length(unique(alldata[alldata$t2d_anyage == 1 & alldata$stroke_HES_self == 1,]$ID))
length(unique(alldata[alldata$t2d_anyage == 1 & alldata$stroke_HES_self == 1,]$ID))/length(unique(alldata$ID))*100

## Read in biomarker assay dates

system("dx download /#####/assay_dates_participant.csv")
assaydata <- read.csv("assay_dates_participant.csv", header = TRUE, stringsAsFactors = FALSE)
alldata <- merge(alldata, assaydata, by.x = "ID", by.y = "Participant.ID", all.x = TRUE)

## Find summary statistics for sample storage times of HbA1c and glucose
alldata$hba1c_storage <- as.Date(alldata$Glycated.haemoglobin..HbA1c..assay.date...Instance.0) - as.Date(alldata$date_centre_0)
alldata$glucose_storage <- as.Date(alldata$Glucose.assay.date...Instance.0) - as.Date(alldata$date_centre_0)

min(alldata$hba1c_storage, na.rm = TRUE)/365.25
max(alldata$hba1c_storage, na.rm = TRUE)/365.25
median(alldata$hba1c_storage, na.rm = TRUE)/365.25

min(alldata$glucose_storage, na.rm = TRUE)/365.25
max(alldata$glucose_storage, na.rm = TRUE)/365.25
median(alldata$glucose_storage, na.rm = TRUE)/365.25

## Determine the MAF for the IDs remaining in the cohort (e.g. those with pheno/ethnic data) - for self-reported ethnicity

ethnicities <- c("White", "Black", "Asian", "Mixed", "Other")
mafdata <- data.frame(matrix(NA, nrow = 3*2*length(ethnicities), ncol = 4))
colnames(mafdata) <- c("Variant", "Sex", "Ethnicity", "MAF")
mafdata$Variant <- rep(c("23:154536002:C:T", "23:154534419:G:A"), each = 3*length(ethnicities))
mafdata$Sex <- rep(c("Both", "Male", "Female"), each = length(ethnicities))
mafdata$Ethnicity <- ethnicities
for (i in 1:nrow(mafdata)) {
  subdata <- alldata[!is.na(alldata[mafdata$Variant[i]]),]
  if (mafdata$Sex[i] != "Both") {
    subdata <- subdata[subdata$Sex == mafdata$Sex[i],]
  }
  if (mafdata$Ethnicity[i] %in% c("White", "Black", "Asian", "Mixed", "Other")) {
    subdata <- subdata[subdata$ethnic_group == mafdata$Ethnicity[i],]
  } else {
    subdata <- subdata[!is.na(subdata$sub_ethnic_group) & subdata$sub_ethnic_group == mafdata$Ethnicity[i],]
  }
  mafdata$MAF[i] <- sum(subdata[mafdata$Variant[i]])/(2*nrow(subdata))
}
mafdata <- mafdata[order(mafdata$Variant, decreasing = TRUE),]
mafdata$Prevalence <- 100*mafdata$MAF

write.table(mafdata, file = "MAF_selfreport_pheno_cohort_only.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload MAF_selfreport_pheno_cohort_only.txt")

## Determine the prevalence of G6PD deficiency diagnoses in carriers

myresults <- data.frame(matrix(NA, nrow = 2*length(ethnicities)*5, ncol = 6))
colnames(myresults) <- c("Variant", "Ethnicity", "Sex", "Genotype", "N", "G6PD_deficiency")
myresults$Variant <- rep(c("23:154536002:C:T", "23:154534419:G:A"), each = length(ethnicities)*5)
myresults$Ethnicity <- rep(ethnicities, each = 5)
myresults$Sex <- c(rep("Male", 2), rep("Female", 3))
myresults$Genotype <- c(0,2,0:2)
for (i in 1:nrow(myresults)) {
  subdata <- alldata[alldata$Sex == myresults$Sex[i],]
  subdata <- subdata[subdata$ethnic_group == myresults$Ethnicity[i],]
  subdata <- subdata[!is.na(subdata[myresults$Variant[i]]) & subdata[myresults$Variant[i]] == myresults$Genotype[i],]
  myresults$N[i] <- length(unique(subdata$ID))
  myresults$G6PD_deficiency[i] <- length(unique(subdata[subdata$G6PD == 1,]$ID))
}

write.table(myresults, file = "genotype_g6pd.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload genotype_g6pd.txt")

### HbA1c and random glucose analyses ###

## Determine participants meeting exclusion criteria for HbA1c and glucose analyses

# Find number of starting individuals before applying any exclusion criteria (UK Biobank)
length(unique(alldata$ID))

# Find number with missing variables
length(unique(alldata[is.na(alldata$HbA1c),]$ID))
length(unique(alldata[is.na(alldata$Glucose),]$ID))
length(unique(alldata[is.na(alldata$HbA1c) | is.na(alldata$Glucose),]$ID))

# Find number with HbA1c > 184 mmol/mol (maximum detectable value)
length(unique(alldata[alldata$HbA1c > 184,]$ID))

# Find number whose only measurement is taken after diabetes (any) diagnosis
length(unique(alldata[alldata$diabetes_loose == 1,]$ID))

# Find number whose only measurement was taken during gestation or postpartum period of pregnancy
length(unique(alldata[alldata$pregnant == 1,]$ID))

length(unique(c(alldata[alldata$diabetes_loose == 1,]$ID, alldata[alldata$pregnant == 1,]$ID)))

## Apply exclusion criteria for HbA1c and glucose analyses

# Exclude those with missing HbA1c or random glucose measurements
hba1cdata <- alldata[!is.na(alldata$HbA1c) & !is.na(alldata$Glucose),]

# Exclude those with uncorrected HbA1c > 184 mmol/mol (maximum detectable value)
hba1cdata <- hba1cdata[hba1cdata$HbA1c <= 184,]

# Exclude individuals who visited after diabetes (any) diagnosis
hba1cdata <- hba1cdata[hba1cdata$diabetes_loose == 0,]

# Exclude individuals who visited during gestation or postpartum period of pregnancy
hba1cdata <- hba1cdata[hba1cdata$pregnant == 0,]

length(unique(hba1cdata$ID))

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
hba1cdata[hba1cdata$Sex == "Male" & !is.na(hba1cdata$`23:154536002:C:T`) & hba1cdata$`23:154536002:C:T` == 2,]$`23:154536002:C:T` <- 1
hba1cdata[hba1cdata$Sex == "Male" & !is.na(hba1cdata$`23:154534419:G:A`) & hba1cdata$`23:154534419:G:A` == 2,]$`23:154534419:G:A` <- 1

hba1cdata$genotype <- NA
hba1cdata[hba1cdata$ethnic_group == "Black",]$genotype <- hba1cdata[hba1cdata$ethnic_group == "Black",]$`23:154536002:C:T`
hba1cdata[hba1cdata$ethnic_group == "Asian",]$genotype <- hba1cdata[hba1cdata$ethnic_group == "Asian",]$`23:154534419:G:A`
hba1cdata$ethnic_group <- factor(hba1cdata$ethnic_group, levels = c("White", "Black", "Asian", "Mixed", "Other"))

## Plot HbA1c and RG violin plots for genotypes for each ethnicity/sex group

# Generate genotype and sample size labels required for plots
hba1cdata$label <- hba1cdata$sub_label <- hba1cdata$label2 <- hba1cdata$sub_label2 <- hba1cdata$N <- hba1cdata$sub_N <- NA
hba1cdata$Sex <- factor(hba1cdata$Sex, levels = c("Male", "Female"))
afrdata <- aisdata <- hba1cdata
afrdata <- afrdata[!is.na(afrdata$`23:154536002:C:T`),]
aisdata <- aisdata[!is.na(aisdata$`23:154534419:G:A`),]

tabdata <- data.frame(matrix(NA, nrow = 2*length(ethnicities)*5, ncol = 5))
colnames(tabdata) <- c("Variant", "Ethnicity", "Sex", "Genotype", "Status")
tabdata$Variant <- rep(c("23:154536002:C:T", "23:154534419:G:A"), each = length(ethnicities)*5)
tabdata$Ethnicity <- rep(ethnicities, each = 5)
tabdata$Sex <- c(rep("Male", 2), rep("Female", 3))
tabdata$Genotype <- c(0, 1, 0:2)
tabdata$Status <- rep(c("No mutations", "Hemizygote", "No mutations", "Heterozygote", "Homozygote"), times = length(ethnicities))

for (i in 1:nrow(tabdata)) {
  ethnicity <- tabdata$Ethnicity[i]
  sex <- tabdata$Sex[i]
  genotype <- tabdata$Genotype[i]
  status <- tabdata$Status[i]
  subdata <- hba1cdata[hba1cdata$ethnic_group == ethnicity & hba1cdata$Sex == sex & !is.na(hba1cdata[tabdata$Variant[i]]) & hba1cdata[tabdata$Variant[i]] == genotype,]
  N <- prettyNum(nrow(subdata), big.mark = ",", scientific = FALSE)
  if (N != 0) {
    if (tabdata$Variant[i] == "23:154536002:C:T") {
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$label <- paste0(status, "\n N = ", N)
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$label2 <- paste0(status, " (N = ", N, ")")
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$N <- nrow(subdata)
    } else if (tabdata$Variant[i] == "23:154534419:G:A") {
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$label <- paste0(status, "\n N = ", N)
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$label2 <- paste0(status, " (N = ", N, ")")
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$N <- nrow(subdata)
    }
  }
}

afrdata <- afrdata[order(afrdata$Sex, afrdata$`23:154536002:C:T`),]
afrdata$label <- factor(afrdata$label, levels = unique(afrdata$label))
afrdata$label2 <- factor(afrdata$label2, levels = unique(afrdata$label2))
afrdata$sub_label <- factor(afrdata$sub_label, levels = unique(afrdata$sub_label))
afrdata$sub_label2 <- factor(afrdata$sub_label2, levels = unique(afrdata$sub_label2))

aisdata <- aisdata[order(aisdata$Sex, aisdata$`23:154536002:C:T`),]
aisdata$label <- factor(aisdata$label, levels = unique(aisdata$label))
aisdata$label2 <- factor(aisdata$label2, levels = unique(aisdata$label2))
aisdata$sub_label <- factor(aisdata$sub_label, levels = unique(aisdata$sub_label))
aisdata$sub_label2 <- factor(aisdata$sub_label2, levels = unique(aisdata$sub_label2))

# Test normality + equality of variance for HbA1c/glucose tests for each ethnicity + sex combination
paradata <- data.frame(matrix(NA, nrow = 2*2*5, ncol = 8))
colnames(paradata) <- c("Variant", "Ethnicity", "Sex", "Genotype", "Measure", "N", "Norm.P", "Var.P")
paradata$Variant <- rep(c("AFR", "AIS"), each = 10)
paradata$Ethnicity <- rep(c("Black", "Asian"), each = 10)
paradata$Sex <- c(rep("Male", 2*2), rep("Female", 3*2))
paradata$Genotype <- c(rep(0:1, 2), rep(0:2, 2))
paradata$Measure <- c(rep(c("HbA1c", "Glucose"), each = 2), rep(c("HbA1c", "Glucose"), each = 3))

for (i in 1:nrow(paradata)) {
  if (paradata$Variant[i] == "AFR") {
    subdata <- afrdata
  } else {
    subdata <- aisdata
  }
  subdata <- subdata[subdata$ethnic_group == paradata$Ethnicity[i] & subdata$Sex == paradata$Sex[i],]
  # Apply F-test (across genotypes) to test equality of variance
  if (paradata$Genotype[i] == 0) {
    if (paradata$Sex[i] == "Male" | (paradata$Sex[i] == "Female" & length(unique(subdata$label)) == 2)) {
      if (paradata$Measure[i] == "HbA1c") {
        paradata$Var.P[i] <- var.test(HbA1c ~ genotype, data = subdata, alternative = "two.sided")$p.value
      } else {
        paradata$Var.P[i] <- var.test(Glucose ~ genotype, data = subdata, alternative = "two.sided")$p.value
      }
    } else {
      if (paradata$Measure[i] == "HbA1c") {
        paradata$Var.P[i] <- bartlett.test(HbA1c ~ genotype, data = subdata)$p.value
      } else {
        paradata$Var.P[i] <- bartlett.test(Glucose ~ genotype, data = subdata)$p.value
      }
    }
  }
  # Apply Shapiro-Wilk test (by genotype) to test normality
  subdata <- subdata[subdata$genotype == paradata$Genotype[i],]
  if (paradata$Measure[i] == "HbA1c") {
    paradata$N[i] <- length(unique(subdata[!is.na(subdata$HbA1c),]$ID))
    paradata$Norm.P[i] <- shapiro.test(subdata$HbA1c)$p.value
  } else {
    paradata$N[i] <- length(unique(subdata[!is.na(subdata$Glucose),]$ID))
    paradata$Norm.P[i] <- shapiro.test(subdata$Glucose)$p.value
  }
}
paradata[paradata$N < 5,]$N <- "<5"

write.table(paradata, file = "normality_test_HbA1c_gluocse.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload normality_test_HbA1c_gluocse.txt")

# Create plot functions to test normality for violin plot labels
paratest1 <- function(variant, ethnicity, sex) {
  if (!(variant %in% c("AFR", "AIS")) | !(ethnicity %in% ethnicities) | !(sex %in% c("Male", "Female"))) {
    stop("Missing or incorrect function input provided")
  }
  # Subset the appropriate dataframe
  if (variant == "AFR") {
    subdata <- afrdata
  } else {
    subdata <- aisdata
  }
  subdata <- subdata[subdata$ethnic_group == ethnicity & subdata$Sex == sex,]
  # Produce density plots of HbA1c + glucose by genotype
  x <- ggplot(subdata, aes(x = HbA1c, color = factor(genotype))) +
    geom_density() + ggtitle("HbA1c") +
    theme_bw() + xlab("HbA1c (mmol/mol)") + theme(text = element_text(size = 32))
  y <- ggplot(subdata, aes(x = Glucose, color = factor(genotype))) +
    geom_density() + ggtitle("Glucose") +
    theme_bw() + xlab("Glucose (mmol/L)") + theme(text = element_text(size = 32))
  if (sex == "Male") {
    x <- x + scale_fill_manual(values = cbPalette[3:2])
    y <- y + scale_fill_manual(values = cbPalette[3:2])
  } else {
    if (length(unique(subdata$label)) == 3) {
      x <- x + scale_fill_manual(values = cbPalette[c(3:4,2)])
      y <- y + scale_fill_manual(values = cbPalette[c(3:4,2)])
    } else {
      x <- x + scale_fill_manual(values = cbPalette[3:4])
      y <- y + scale_fill_manual(values = cbPalette[3:4])
    }
  }
  return(grid.arrange(x, y, ncol = 2))
}

paratest2 <- function(variant, ethnicity, sex) {
  if (!(variant %in% c("AFR", "AIS")) | !(ethnicity %in% ethnicities) | !(sex %in% c("Male", "Female"))) {
    stop("Missing or incorrect function input provided")
  }
  # Subset the appropriate dataframe
  if (variant == "AFR") {
    subdata <- afrdata
  } else {
    subdata <- aisdata
  }
  subdata <- subdata[subdata$ethnic_group == ethnicity & subdata$Sex == sex,]
  # Produce QQ plots of HbA1c + glucose by genotype
  x <- ggplot(subdata, aes(sample = HbA1c, color = factor(genotype))) +
    stat_qq() + stat_qq_line() + ggtitle("HbA1c") +
    theme_bw() + theme(text = element_text(size = 32))
  y <- ggplot(subdata, aes(sample = Glucose, color = factor(genotype))) +
    stat_qq() + stat_qq_line() + ggtitle("Glucose") +
    theme_bw() + theme(text = element_text(size = 32))
  if (sex == "Male") {
    x <- x + scale_fill_manual(values = cbPalette[3:2])
    y <- y + scale_fill_manual(values = cbPalette[3:2])
  } else {
    if (length(unique(subdata$label)) == 3) {
      x <- x + scale_fill_manual(values = cbPalette[c(3:4,2)])
      y <- y + scale_fill_manual(values = cbPalette[c(3:4,2)])
    } else {
      x <- x + scale_fill_manual(values = cbPalette[3:4])
      y <- y + scale_fill_manual(values = cbPalette[3:4])
    }
  }
  return(grid.arrange(x, y, ncol = 2))
}

# African variant (23:154536002:C:T)
png("male_23:154536002:C:T_black_QQ_plot.png", 1400, 850)
paratest2(variant = "AFR", ethnicity = "Black", sex = "Male")
dev.off()

png("female_23:154536002:C:T_black_QQ_plot.png", 1400, 850)
paratest2(variant = "AFR", ethnicity = "Black", sex = "Female")
dev.off()

# Asian variant (23:154534419:G:A)
png("male_23:154534419:G:A_asian_QQ_plot.png", 1400, 850)
paratest2(variant = "AIS", ethnicity = "Asian", sex = "Male")
dev.off()

png("female_23:154534419:G:A_asian_QQ_plot.png", 1400, 850)
paratest2(variant = "AIS", ethnicity = "Asian", sex = "Female")
dev.off()

# Create function to generate data and labels required and produce violin plots
violinplot <- function(variant, ethnicity, sex, parametric.HbA1c, parametric.glucose) {
  if (!(variant %in% c("AFR", "AIS")) | !(ethnicity %in% ethnicities) | !(sex %in% c("Male", "Female")) |
      !(parametric.HbA1c %in% c("TRUE", "FALSE")) | !(parametric.glucose %in% c("TRUE", "FALSE"))) {
    stop("Missing or incorrect function input provided")
  }
  # Subset the appropriate dataframe
  if (variant == "AFR") {
    subdata <- afrdata
  } else {
    subdata <- aisdata
  }
  subdata <- subdata[subdata$ethnic_group == ethnicity & subdata$Sex == sex,]
  ## If male or female with only two genotype groups + meeting parametric assumptions
  if (sex == "Male" | (sex == "Female" & length(unique(subdata$label)) == 2)) {
    if (parametric.HbA1c == TRUE) {
      # Apply two-sample t-test
      hba1cpval <- t.test(HbA1c ~ genotype, data = subdata)$p.value
      # Compute Cohen's D
      hba1cES <- cohen.d(HbA1c ~ factor(genotype), data = subdata)$estimate
    } else {
      # Apply Mann-Whitney-U test
      hba1cpval <- wilcox.test(HbA1c ~ genotype, data = subdata)$p.value
      # Compute Cliff's delta
      hba1cES <- cliff.delta(HbA1c ~ genotype, data = subdata)$estimate
    }
    if (parametric.glucose == TRUE) {
      # Apply two-sample t-test
      glucosepval <- t.test(Glucose ~ genotype, data = subdata)$p.value
      # Compute Cohen's D
      glucoseES <- cohen.d(Glucose ~ factor(genotype), data = subdata)$estimate
    } else {
      # Apply Mann-Whitney-U test
      glucosepval <- wilcox.test(Glucose ~ genotype, data = subdata)$p.value
      # Compute Cliff's delta
      glucoseES <- cliff.delta(Glucose ~ genotype, data = subdata)$estimate
    }
  } else {
    ## If female (and participants in each of three genotype groups) + meeting parametric assumptions
    if (parametric.HbA1c == TRUE) {
      # Apply ANOVA
      hba1caov <- aov(HbA1c ~ genotype, data = subdata)
      hba1cpval <- summary(hba1caov)[[1]][["Pr(>F)"]][1]
      # Compute Eta-squared
      hba1cES <- etaSquared(hba1caov)[1,1]
    } else {
      # Apply Kruskal-Wallis test
      hba1cpval <- kruskal.test(HbA1c ~ genotype, data = subdata)$p.value
      # Compute Eta-squared
      hba1cES <- kruskal_effsize(HbA1c ~ genotype, data = subdata)$effsize
    }
    if (parametric.glucose == TRUE) {
      # Apply ANOVA
      glucoseaov <- aov(Glucose ~ genotype, data = subdata)
      glucosepval <- summary(glucoseaov)[[1]][["Pr(>F)"]][1]
      # Compute Eta-squared
      glucoseES <- etaSquared(glucoseaov)[1,1]
    } else {
      # Apply Kruskal-Wallis test
      glucosepval <- kruskal.test(Glucose ~ genotype, data = subdata)$p.value
      # Compute Eta-squared
      glucoseES <- kruskal_effsize(Glucose ~ genotype, data = subdata)$effsize
    }
  }
  if (hba1cpval < 0.001) {
    hba1cpval <- paste0("p=", signif(hba1cpval, digits = 1))
  } else {
    hba1cpval <- paste0("p=", round(hba1cpval, digits = 3))
  }
  if (glucosepval < 0.001) {
    glucosepval <- paste0("p=", signif(glucosepval, digits = 1))
  } else {
    glucosepval <- paste0("p=", round(glucosepval, digits = 3))
  }
  hba1cES <- paste0("ES=", format(round(hba1cES, digits = 2), nsmall = 2))
  glucoseES <- paste0("ES=", format(round(glucoseES, digits = 2), nsmall = 2))
  # Convert HbA1c values from mmol/mol to % for plotting (% will be on left and mmol/mol on right axis of plot)
  subdata$HbA1c_mmolmol <- subdata$HbA1c
  subdata$HbA1c <- subdata$HbA1c_mmolmol/10.929 + 2.15
  # Remove groups where N < 5 (as these cannot be plotted)
  subdata <- subdata[subdata$N >= 5 | subdata$N == 0,]
  # Calculate the truncation limits based on MAD
  highlimit_HbA1c <- median(subdata$HbA1c) + (5*mad(subdata$HbA1c))
  lowlimit_HbA1c <- max(c(min(subdata$HbA1c), (median(subdata$HbA1c) - (5*mad(subdata$HbA1c)))))
  nabove_HbA1c <- aggregate(HbA1c ~ label, data = subdata[subdata$HbA1c > highlimit_HbA1c,], length)
  maxvals_HbA1c <- aggregate(HbA1c ~ label, data = subdata, max)
  highlimit_Glucose <- median(subdata$Glucose) + (5*mad(subdata$Glucose))
  lowlimit_Glucose <- max(c(min(subdata$Glucose), (median(subdata$Glucose) - (5*mad(subdata$Glucose)))))
  nabove_Glucose <- aggregate(Glucose ~ label, data = subdata[subdata$Glucose > highlimit_Glucose,], length)
  maxvals_Glucose <- aggregate(Glucose ~ label, data = subdata, max)
  # Create dataframe containing labels and variables defining location of labels for plots
  maxlabs_HbA1c <- merge(nabove_HbA1c, maxvals_HbA1c, by = "label")
  maxlabs_HbA1c$text <- paste0("\U2191 N=", maxlabs_HbA1c$HbA1c.x, "\nMax=", trimws(format(round(maxlabs_HbA1c$HbA1c.y, digits = 1), nsmall = 1)), "%\n[",
                               trimws(format(round(subdata[subdata$HbA1c == maxlabs_HbA1c$HbA1c.y,]$HbA1c_mmolmol, digits = 1), nsmall = 1)), "mmol/mol]")
  maxlabs_HbA1c$HbA1c <- highlimit_HbA1c
  maxlabs_HbA1c <- merge(maxlabs_HbA1c, unique(subdata["label"]), by = "label")
  maxlabs_Glucose <- merge(nabove_Glucose, maxvals_Glucose, by = "label")
  maxlabs_Glucose$text <- paste0("\U2191 N=", maxlabs_Glucose$Glucose.x, "\nMax=", trimws(format(round(maxlabs_Glucose$Glucose.y, digits = 1), nsmall = 1)), "mmol/L")
  maxlabs_Glucose$Glucose <- highlimit_Glucose
  maxlabs_Glucose <- merge(maxlabs_Glucose, unique(subdata["label"]), by = "label")
  # Generate plot for specific measure
  if (all(subdata$N >= 10)) {
    x <- ggplot(subdata, aes(x = factor(label), y = HbA1c)) +
      geom_violin(aes(fill = factor(label)))
    y <- ggplot(subdata, aes(x = factor(label), y = Glucose)) +
      geom_violin(aes(fill = factor(label)))
  } else {
    subdata2 <- subdata
    subdata2[subdata2$N < 10,]$HbA1c <- 1000
    subdata2[subdata2$N < 10,]$Glucose <- 1000
    x <- ggplot(subdata[subdata$N >= 10,], aes(x = factor(label), y = HbA1c)) +
      geom_violin(data = subdata2, aes(fill = factor(label))) +
      geom_dotplot(data = subdata[subdata$N < 10,], aes(fill = factor(label)), binaxis = "y", stackdir = "center", dotsize = 0.75, stackratio = 1.5)
    y <- ggplot(subdata[subdata$N >= 10,], aes(x = factor(label), y = Glucose)) +
      geom_violin(data = subdata2, aes(fill = factor(label))) +
      geom_dotplot(data = subdata[subdata$N < 10,], aes(fill = factor(label)), binaxis = "y", stackdir = "center", dotsize = 0.75, stackratio = 1.5)
  }
  x <- x + geom_boxplot(width = 0.1, fill = "white") + ggtitle("HbA1c") +
    ylab("HbA1c (%)") + scale_y_continuous(sec.axis = sec_axis(trans = ~(.-2.15)*10.929, name = "HbA1c (mmol/mol)"), limits = c(lowlimit_HbA1c, highlimit_HbA1c)) +
    theme_bw() + geom_text(data = maxlabs_HbA1c, aes(label = text), size = 7, hjust = -0.1, vjust = 1) + xlab("Genotype") +
    theme(text = element_text(size = 32)) + theme(legend.position = "none")
  y <- y + geom_boxplot(width = 0.1, fill = "white") + ggtitle("Random glucose") +
    ylab("Random glucose (mmol/L)") + ylim(lowlimit_Glucose, highlimit_Glucose) +
    theme_bw() + geom_text(data = maxlabs_Glucose, aes(label = text), size = 7, hjust = -0.1, vjust = 1) + xlab("Genotype") +
    theme(text = element_text(size = 32)) + theme(legend.position = "none")
  if (length(unique(subdata$label)) == 2) {
    x <- x + annotate("text", x = 1.5, y = lowlimit_HbA1c + (((highlimit_HbA1c - lowlimit_HbA1c)/3)*2), label = paste0(hba1cES, "\n", hba1cpval), size = 8)
    if (any(grepl("Hemizygote", maxlabs_HbA1c$label)) | any(grepl("Heterozygote", maxlabs_HbA1c$label))) {
      if ((floor(log10(round(maxlabs_HbA1c[grepl("Hemizygote", maxlabs_HbA1c$label) | grepl("Heterozygote", maxlabs_HbA1c$label),]$HbA1c.y, digits = 1))) + 1 == 1)) {
        x <- x + expand_limits(x = 2.65)
      } else {
        x <- x + expand_limits(x = 2.75)
      }
    }
    y <- y + annotate("text", x = 1.5, y = lowlimit_Glucose + (((highlimit_Glucose - lowlimit_Glucose)/3)*2), label = paste0(glucoseES, "\n", glucosepval), size = 8)
    if (any(grepl("Hemizygote", maxlabs_Glucose$label)) | any(grepl("Heterozygote", maxlabs_Glucose$label))) {
      if ((floor(log10(round(maxlabs_Glucose[grepl("Hemizygote", maxlabs_Glucose$label) | grepl("Heterozygote", maxlabs_Glucose$label),]$Glucose.y, digits = 1))) + 1 == 1)) {
        y <- y + expand_limits(x = 2.65)
      } else {
        y <- y + expand_limits(x = 2.75)
      }
    }
  } else {
    x <- x + annotate("text", x = 2.5, y = lowlimit_HbA1c + (((highlimit_HbA1c - lowlimit_HbA1c)/3)*2), label = paste0(hba1cES, "\n", hba1cpval), size = 8)
    if (any(grepl("Homozygote", maxlabs_HbA1c$label))) {
      if ((floor(log10(round(maxlabs_HbA1c[grepl("Homozygote", maxlabs_HbA1c$label),]$HbA1c.y, digits = 1))) + 1 == 1)) {
        x <- x + expand_limits(x = 3.65)
      } else {
        x <- x + expand_limits(x = 3.75)
      }
    }
    y <- y + annotate("text", x = 2.5, y = lowlimit_Glucose + (((highlimit_Glucose - lowlimit_Glucose)/3)*2), label = paste0(glucoseES, "\n", glucosepval), size = 8)
    if (any(grepl("Homozygote", maxlabs_Glucose$label))) {
      if ((floor(log10(round(maxlabs_Glucose[grepl("Homozygote", maxlabs_Glucose$label),]$Glucose.y, digits = 1))) + 1 == 1)) {
        y <- y + expand_limits(x = 3.65)
      } else {
        y <- y + expand_limits(x = 3.75)
      }
    }
  }
  if (sex == "Male") {
    x <- x + scale_fill_manual(values = cbPalette[3:2])
    y <- y + scale_fill_manual(values = cbPalette[3:2])
  } else {
    if (length(unique(subdata$label)) == 3) {
      x <- x + scale_fill_manual(values = cbPalette[c(3:4,2)])
      y <- y + scale_fill_manual(values = cbPalette[c(3:4,2)])
    } else {
      x <- x + scale_fill_manual(values = cbPalette[3:4])
      y <- y + scale_fill_manual(values = cbPalette[3:4])
    }
  }
  return(grid.arrange(x, y, ncol = 2))
}

# African variant (23:154536002:C:T)
png("male_23:154536002:C:T_black_violin_plot.png", 1400, 850)
violinplot(variant = "AFR", ethnicity = "Black", sex = "Male", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

png("female_23:154536002:C:T_black_violin_plot.png", 1500, 850)
violinplot(variant = "AFR", ethnicity = "Black", sex = "Female", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

# Asian variant (23:154534419:G:A)
png("male_23:154534419:G:A_asian_violin_plot.png", 1400, 850)
violinplot(variant = "AIS", ethnicity = "Asian", sex = "Male", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

png("female_23:154534419:G:A_asian_violin_plot.png", 1400, 850)
violinplot(variant = "AIS", ethnicity = "Asian", sex = "Female", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

system("dx upload *_violin_plot.png")

### Sensitivity analysis - compare HbA1c and RG in individuals with diabetes at assessment centre ###
diabdata <- alldata[alldata$diabetes_strict_prev == 1,]

# Find number of starting individuals before applying any exclusion criteria (UK Biobank)
length(unique(diabdata$ID))

# Find number with missing variables
length(unique(diabdata[is.na(diabdata$HbA1c),]$ID))
length(unique(diabdata[is.na(diabdata$Glucose),]$ID))
length(unique(diabdata[is.na(diabdata$HbA1c) | is.na(diabdata$Glucose),]$ID))

# Find number with HbA1c > 184 mmol/mol (maximum detectable value)
length(unique(diabdata[diabdata$HbA1c > 184,]$ID))

## Apply exclusion criteria for HbA1c and glucose analyses

# Exclude those with missing HbA1c or random glucose measurements
hba1cdata <- diabdata[!is.na(diabdata$HbA1c) & !is.na(diabdata$Glucose),]

# Exclude those with uncorrected HbA1c > 184 mmol/mol (maximum detectable value)
hba1cdata <- hba1cdata[hba1cdata$HbA1c <= 184,]

length(unique(hba1cdata$ID))

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
hba1cdata[hba1cdata$Sex == "Male" & !is.na(hba1cdata$`23:154536002:C:T`) & hba1cdata$`23:154536002:C:T` == 2,]$`23:154536002:C:T` <- 1
hba1cdata[hba1cdata$Sex == "Male" & !is.na(hba1cdata$`23:154534419:G:A`) & hba1cdata$`23:154534419:G:A` == 2,]$`23:154534419:G:A` <- 1

hba1cdata$genotype <- NA
hba1cdata[hba1cdata$ethnic_group == "Black",]$genotype <- hba1cdata[hba1cdata$ethnic_group == "Black",]$`23:154536002:C:T`
hba1cdata[hba1cdata$ethnic_group == "Asian",]$genotype <- hba1cdata[hba1cdata$ethnic_group == "Asian",]$`23:154534419:G:A`
hba1cdata$ethnic_group <- factor(hba1cdata$ethnic_group, levels = c("White", "Black", "Asian", "Mixed", "Other"))

## Plot HbA1c and RG violin plots for genotypes for each ethnicity/sex group

# Generate genotype and sample size labels required for plots
hba1cdata$label <- hba1cdata$sub_label <- hba1cdata$label2 <- hba1cdata$sub_label2 <- hba1cdata$N <- hba1cdata$sub_N <- NA
hba1cdata$Sex <- factor(hba1cdata$Sex, levels = c("Male", "Female"))
afrdata <- aisdata <- hba1cdata
afrdata <- afrdata[!is.na(afrdata$`23:154536002:C:T`),]
aisdata <- aisdata[!is.na(aisdata$`23:154534419:G:A`),]

tabdata <- data.frame(matrix(NA, nrow = 2*length(ethnicities)*5, ncol = 5))
colnames(tabdata) <- c("Variant", "Ethnicity", "Sex", "Genotype", "Status")
tabdata$Variant <- rep(c("23:154536002:C:T", "23:154534419:G:A"), each = length(ethnicities)*5)
tabdata$Ethnicity <- rep(ethnicities, each = 5)
tabdata$Sex <- c(rep("Male", 2), rep("Female", 3))
tabdata$Genotype <- c(0, 1, 0:2)
tabdata$Status <- rep(c("No mutations", "Hemizygote", "No mutations", "Heterozygote", "Homozygote"), times = length(ethnicities))

for (i in 1:nrow(tabdata)) {
  ethnicity <- tabdata$Ethnicity[i]
  sex <- tabdata$Sex[i]
  genotype <- tabdata$Genotype[i]
  status <- tabdata$Status[i]
  subdata <- hba1cdata[hba1cdata$ethnic_group == ethnicity & hba1cdata$Sex == sex & !is.na(hba1cdata[tabdata$Variant[i]]) & hba1cdata[tabdata$Variant[i]] == genotype,]
  N <- prettyNum(nrow(subdata), big.mark = ",", scientific = FALSE)
  if (N != 0) {
    if (tabdata$Variant[i] == "23:154536002:C:T") {
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$label <- paste0(status, "\n N = ", N)
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$label2 <- paste0(status, " (N = ", N, ")")
      afrdata[afrdata$ethnic_group == ethnicity & afrdata$Sex == sex & afrdata$`23:154536002:C:T` == genotype,]$N <- nrow(subdata)
    } else if (tabdata$Variant[i] == "23:154534419:G:A") {
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$label <- paste0(status, "\n N = ", N)
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$label2 <- paste0(status, " (N = ", N, ")")
      aisdata[aisdata$ethnic_group == ethnicity & aisdata$Sex == sex & aisdata$`23:154534419:G:A` == genotype,]$N <- nrow(subdata)
    }
  }
}

afrdata <- afrdata[order(afrdata$Sex, afrdata$`23:154536002:C:T`),]
afrdata$label <- factor(afrdata$label, levels = unique(afrdata$label))
afrdata$label2 <- factor(afrdata$label2, levels = unique(afrdata$label2))
afrdata$sub_label <- factor(afrdata$sub_label, levels = unique(afrdata$sub_label))
afrdata$sub_label2 <- factor(afrdata$sub_label2, levels = unique(afrdata$sub_label2))

aisdata <- aisdata[order(aisdata$Sex, aisdata$`23:154536002:C:T`),]
aisdata$label <- factor(aisdata$label, levels = unique(aisdata$label))
aisdata$label2 <- factor(aisdata$label2, levels = unique(aisdata$label2))
aisdata$sub_label <- factor(aisdata$sub_label, levels = unique(aisdata$sub_label))
aisdata$sub_label2 <- factor(aisdata$sub_label2, levels = unique(aisdata$sub_label2))

# Test normality + equality of variance for HbA1c/glucose tests for each ethnicity + sex combination
paradata <- data.frame(matrix(NA, nrow = 2*2*5, ncol = 8))
colnames(paradata) <- c("Variant", "Ethnicity", "Sex", "Genotype", "Measure", "N", "Norm.P", "Var.P")
paradata$Variant <- rep(c("AFR", "AIS"), each = 10)
paradata$Ethnicity <- rep(c("Black", "Asian"), each = 10)
paradata$Sex <- c(rep("Male", 2*2), rep("Female", 3*2))
paradata$Genotype <- c(rep(0:1, 2), rep(0:2, 2))
paradata$Measure <- c(rep(c("HbA1c", "Glucose"), each = 2), rep(c("HbA1c", "Glucose"), each = 3))

for (i in 1:nrow(paradata)) {
  if (paradata$Variant[i] == "AFR") {
    subdata <- afrdata
  } else {
    subdata <- aisdata
  }
  subdata <- subdata[subdata$ethnic_group == paradata$Ethnicity[i] & subdata$Sex == paradata$Sex[i],]
  # Apply F-test (across genotypes) to test equality of variance
  if (paradata$Genotype[i] == 0) {
    if (paradata$Sex[i] == "Male" | (paradata$Sex[i] == "Female" & length(unique(subdata$label)) == 2)) {
      if (paradata$Measure[i] == "HbA1c") {
        paradata$Var.P[i] <- var.test(HbA1c ~ genotype, data = subdata, alternative = "two.sided")$p.value
      } else {
        paradata$Var.P[i] <- var.test(Glucose ~ genotype, data = subdata, alternative = "two.sided")$p.value
      }
    } else {
      if (paradata$Measure[i] == "HbA1c") {
        paradata$Var.P[i] <- bartlett.test(HbA1c ~ genotype, data = subdata)$p.value
      } else {
        paradata$Var.P[i] <- bartlett.test(Glucose ~ genotype, data = subdata)$p.value
      }
    }
  }
  # Apply Shapiro-Wilk test (by genotype) to test normality
  subdata <- subdata[subdata$genotype == paradata$Genotype[i],]
  if (paradata$Measure[i] == "HbA1c") {
    paradata$N[i] <- length(unique(subdata[!is.na(subdata$HbA1c),]$ID))
    if (paradata$N[i] > 0) {
      paradata$Norm.P[i] <- shapiro.test(subdata$HbA1c)$p.value
    }
  } else {
    paradata$N[i] <- length(unique(subdata[!is.na(subdata$Glucose),]$ID))
    if (paradata$N[i] > 0) {
      paradata$Norm.P[i] <- shapiro.test(subdata$Glucose)$p.value
    }
  }
}
paradata[paradata$N != 0 & paradata$N < 5,]$N <- "<5"

write.table(paradata, file = "normality_test_HbA1c_gluocse_diabetes.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload normality_test_HbA1c_gluocse_diabetes.txt")

# Create plots to test normality for violin plot labels

# African variant (23:154536002:C:T)
png("male_23:154536002:C:T_black_QQ_plot_diabetes.png", 1400, 850)
paratest2(variant = "AFR", ethnicity = "Black", sex = "Male")
dev.off()

png("female_23:154536002:C:T_black_QQ_plot_diabetes.png", 1400, 850)
paratest2(variant = "AFR", ethnicity = "Black", sex = "Female")
dev.off()

# Asian variant (23:154534419:G:A)
png("male_23:154534419:G:A_asian_QQ_plot_diabetes.png", 1400, 850)
paratest2(variant = "AIS", ethnicity = "Asian", sex = "Male")
dev.off()

png("female_23:154534419:G:A_asian_QQ_plot_diabetes.png", 1400, 850)
paratest2(variant = "AIS", ethnicity = "Asian", sex = "Female")
dev.off()

# African variant (23:154536002:C:T)
png("male_23:154536002:C:T_black_violin_plot_diabetes.png", 1400, 850)
violinplot(variant = "AFR", ethnicity = "Black", sex = "Male", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

png("female_23:154536002:C:T_black_violin_plot_diabetes.png", 1500, 850)
violinplot(variant = "AFR", ethnicity = "Black", sex = "Female", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

# Asian variant (23:154534419:G:A)
png("male_23:154534419:G:A_asian_violin_plot_diabetes.png", 1400, 850)
violinplot(variant = "AIS", ethnicity = "Asian", sex = "Male", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

png("female_23:154534419:G:A_asian_violin_plot_diabetes.png", 1400, 850)
violinplot(variant = "AIS", ethnicity = "Asian", sex = "Female", parametric.HbA1c = FALSE, parametric.glucose = FALSE)
dev.off()

system("dx upload *_violin_plot_diabetes.png")

### Age of T2D diagnoses made since 2011 analyses ###

# Generate binary variable to identify whether T2D was diagnosed after 2011
alldata$t2d_2011 <- 0
alldata[!is.na(alldata$t2d_date) & alldata$t2d_date >= as.Date("2011-1-1"),]$t2d_2011 <- 1

alldata$t2d_2011_GP_self <- 0
alldata[!is.na(alldata$t2d_date_GP_self_min) & alldata$t2d_date_GP_self_min >= as.Date("2011-1-1"),]$t2d_2011_GP_self <- 1

# Generate summary characteristics for cohort
nrow(alldata[alldata$t2d_anyage == 1,])

# Make dataframe of those with T2D only (diagnosed at any time)
alldata <- alldata[alldata$t2d_anyage == 1 & !is.na(alldata$t2d_age),]

alldata <- alldata[alldata$ethnic_group %in% c("Black", "Asian"),]
alldata$ethnic_group <- factor(alldata$ethnic_group, levels = c("Black", "Asian"))
alldata$genotype <- NA
alldata[alldata$ethnic_group == "Black",]$genotype <- alldata[alldata$ethnic_group == "Black",]$`23:154536002:C:T`
alldata[alldata$ethnic_group == "Asian",]$genotype <- alldata[alldata$ethnic_group == "Asian",]$`23:154534419:G:A`
alldata <- alldata[!is.na(alldata$genotype),]

# Restrict the dataframes to those diagnosed by GP or self-reported - and keep the minimum age of these two sources only!
alldata <- alldata[!is.na(alldata$t2d_age_GP_self_min),]

alldata$t2d_age <- alldata$t2d_age_GP_self_min
alldata$t2d_age_origin <- alldata$t2d_age_GP_self_origin

# Generate variable for origin of diagnosis age (centre 1, ..., centre X, GP)
alldata[alldata$t2d_age_origin == "Selfreport",]$t2d_age_origin <- alldata[alldata$t2d_age_origin == "Selfreport",]$centre

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
alldata[alldata$Sex == "Male" & alldata$genotype == 2,]$genotype <- 1

afterdata <- alldata[alldata$t2d_2011_GP_self == 1,]

length(unique(afterdata$ID))

## Generate box/violin plots of age of diagnosis in Black males

subdata <- afterdata[afterdata$ethnic_group == "Black" & afterdata$Sex == "Male",]
subdata$label <- NA
subdata[subdata$genotype == 0,]$label <- paste0("No mutations \n N = ", length(unique(subdata[subdata$genotype == 0,]$ID)))
subdata[subdata$genotype == 1,]$label <- paste0("Hemizygote \n N = ", length(unique(subdata[subdata$genotype == 1,]$ID)))
subdata <- subdata[order(subdata$genotype),]
subdata$label <- factor(subdata$label, levels = unique(subdata$label))

tabdata <- data.frame(matrix(NA, nrow = 7, ncol = 3))
colnames(tabdata) <- c("Age of type 2 \n diabetes \n diagnosis (years)", "No mutations", "Hemizygote")

tabdata[6:7,1] <- c("Mean (SD)", "Difference of \n means (95% CI)")

tabdata$`No mutations`[1] <- mean(subdata[subdata$genotype == 0,]$t2d_age)
tabdata$`No mutations`[2] <- sd(subdata[subdata$genotype == 0,]$t2d_age)

tabdata$Hemizygote[1] <- mean(subdata[subdata$genotype == 1,]$t2d_age)
tabdata$Hemizygote[2] <- sd(subdata[subdata$genotype == 1,]$t2d_age)

tabdata$`No mutations`[3] <- mean(subdata[subdata$genotype == 1,]$t2d_age) - mean(subdata[subdata$genotype == 0,]$t2d_age)
tabdata$`No mutations`[4] <- t.test(subdata[subdata$genotype == 1,]$t2d_age, subdata[subdata$genotype == 0,]$t2d_age, var.equal = TRUE)$conf.int[1]
tabdata$`No mutations`[5] <- t.test(subdata[subdata$genotype == 1,]$t2d_age, subdata[subdata$genotype == 0,]$t2d_age, var.equal = TRUE)$conf.int[2]

tabdata[,2:3] <- round(tabdata[,2:3], digits = 1)
tabdata$`No mutations`[6] <- paste0(tabdata$`No mutations`[1], " (", tabdata$`No mutations`[2], ")")
tabdata$Hemizygote[6] <- paste0(tabdata$Hemizygote[1], ".0 (", tabdata$Hemizygote[2], ")")
tabdata$`No mutations`[7] <- paste0(tabdata$`No mutations`[3], " (", tabdata$`No mutations`[4], ", ", tabdata$`No mutations`[5], ")")
tabdata <- tabdata[6:7,]

tabdata[3,] <- colnames(tabdata)

subdata2 <- subdata
subdata2[subdata2$genotype == 1,]$t2d_age <- 1000

# Apply Mann-Whitney-U test to Black males
t2dpval <- wilcox.test(t2d_age ~ genotype, data = subdata)$p.value

# Compute Cliff's delta
t2dES <- cliff.delta(t2d_age ~ genotype, data = subdata)$estimate

if (t2dpval < 0.001) {
  t2dpval <- paste0("p=", signif(t2dpval, digits = 1))
} else {
  t2dpval <- paste0("p=", round(t2dpval, digits = 3))
}
t2dES <- paste0("ES=", format(round(t2dES, digits = 2), nsmall = 2))

reso <- 600
width <- 1600*reso/72
height <- 1400*reso/72
png("T2D_age_23:154536002:C:T_black_violin_plot.png", width, height, res = reso)
p1 <- ggplot(subdata[subdata$genotype == 0,], aes(x = factor(label), y = t2d_age)) +
  geom_violin(data = subdata2, aes(fill = factor(label))) + geom_boxplot(width = 0.1, fill = "white") +
  geom_dotplot(data = subdata[subdata$genotype == 1,], aes(fill = factor(label)), binaxis = "y", stackdir = "center", dotsize = 0.75, stackratio = 1.5) +
  theme_bw() + theme(legend.position = "none") + xlab("Genotype") + ylab("Age of type 2 diabetes diagnosis (years)") +
  ylim(c(range(subdata$t2d_age))) + scale_fill_manual(values = cbPalette[3:2]) +
  annotate("text", x = 1.5, y = min(subdata$t2d_age) + (((max(subdata$t2d_age) - min(subdata$t2d_age))/5)*4), label = paste0(t2dES, "\n", t2dpval), size = 12) +
  theme(text = element_text(size = 40), plot.margin = unit(c(0.1, 0.1, 0.1, 2.6), "inches"))

pc <- tableGrob(tabdata[3,], rows = NULL, cols = NULL, theme = ttheme_default(base_size = 27.5, padding = unit(c(1, 10), "mm"), core = list(bg_params = list(fill = "grey"), fg_params = list(fontface = "bold"))))
p2 <- tableGrob(tabdata[1,], rows = NULL, cols = NULL, theme = ttheme_default(base_size = 27.5, padding = unit(c(1, 15), "mm")))
p3 <- tableGrob(tabdata[2,1:2], rows = NULL, cols = NULL, theme = ttheme_default(base_size = 27.5, padding = unit(c(1, 10), "mm")))
jn <- gtable_combine(pc, p2, along = 2)
jn <- gtable_combine(jn, p3, along = 2)
jn$widths <- c(0.42, 1, 1)
jn$layout[c(14,16) , "r"] <- 3
grid.arrange(p1, jn, nrow = 2, heights = c(2.5, 0.7))
dev.off()

system("dx upload T2D_age_*_plot.png")

## Compare age of T2D diagnosis across genotypes for each variant/ethnicity grouping

se <- function(x) sqrt(var(x, na.rm = TRUE)/length(x[!is.na(x)]))

# Find the mean age of T2D diagnosis for each group and compare across genotypes for each variant - for diagnosis since 2011
tabdata <- data.frame(matrix(NA, nrow = 2*5, ncol = 10))
colnames(tabdata) <- c("Ethnicity", "Sex", "Genotype", "Status", "N", "Model.Beta", "Model.SE", "Model.LCI", "Model.UCI", "Model.P")
tabdata$Ethnicity <- rep(c("Black", "Asian"), each = 5)
tabdata$Sex <- c(rep("Male", 2), rep("Female", 3))
tabdata$Genotype <- c(0, 1, 0:2)
tabdata$Status <- c("No mutations", "Hemizygote", "No mutations", "Heterozygote", "Homozygote")
for (i in 1:nrow(tabdata)) {
  subdata <- afterdata[afterdata$ethnic_group == tabdata$Ethnicity[i],]
  subdata <- subdata[subdata$Sex == tabdata$Sex[i],]
  if (tabdata$Genotype[i] == 0) {
    if (length(unique(subdata$genotype)) > 1) {
      z <- lm(t2d_age ~ genotype + t2d_age_origin + ethnicity, data = subdata)
      tabdata$Model.Beta[i] <- summary(z)$coefficients["genotype", "Estimate"]
      tabdata$Model.SE[i] <- summary(z)$coefficients["genotype", "Std. Error"]
      tabdata$Model.LCI[i] <- tabdata$Model.Beta[i] - (1.96*tabdata$Model.SE[i])
      tabdata$Model.UCI[i] <- tabdata$Model.Beta[i] + (1.96*tabdata$Model.SE[i])
      tabdata$Model.P[i] <- summary(z)$coefficients["genotype", "Pr(>|t|)"]
    }
  }
  subdata <- subdata[subdata$genotype == tabdata$Genotype[i],]
  tabdata$N[i] <- length(unique(subdata$ID))
}

write.table(tabdata, file = "sum_model_T2D_age_after2011.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload sum_model_T2D_age_after2011.txt")

# Generate model diagnostic plots for the regression models
mod_m_age_t2d <- lm(t2d_age ~ genotype + t2d_age_origin + ethnicity, data = afterdata[afterdata$ethnic_group == "Black" & afterdata$Sex == "Male",])
png("UKB_black_male_diagnostic_plots.png", 800, 800)
par(mfrow = c(2, 2))
plot(mod_m_age_t2d, id.n = 0)
dev.off()

mod_f_age_t2d <- lm(t2d_age ~ genotype + t2d_age_origin + ethnicity, data = afterdata[afterdata$ethnic_group == "Black" & afterdata$Sex == "Female",])
png("UKB_black_female_diagnostic_plots.png", 800, 800)
par(mfrow = c(2, 2))
plot(mod_f_age_t2d, id.n = 0)
dev.off()

mod_m_age_t2d <- lm(t2d_age ~ genotype + t2d_age_origin + ethnicity, data = afterdata[afterdata$ethnic_group == "Asian" & afterdata$Sex == "Male",])
png("UKB_asian_male_diagnostic_plots.png", 800, 800)
par(mfrow = c(2, 2))
plot(mod_m_age_t2d, id.n = 0)
dev.off()

mod_f_age_t2d <- lm(t2d_age ~ genotype + t2d_age_origin + ethnicity, data = afterdata[afterdata$ethnic_group == "Asian" & afterdata$Sex == "Female",])
png("UKB_asian_female_diagnostic_plots.png", 800, 800)
par(mfrow = c(2, 2))
plot(mod_f_age_t2d, id.n = 0)
dev.off()

system("dx upload UKB_*_diagnostic_plots.png")

## Conduct meta-analysis across the different cohorts/variants/ethnicities groupings

# Read in Genes & Health model results for age of T2D diagnosis after 2011
gnhdata <- data.frame(Study = "G&H", Ethnicity = "South Asian", Sex = c("Male", "Female"),
                      N.0 = c(3621, 3490), N.1 = c(19, 57), N.2 = c(NA, 3),
                      Model.Beta = c(2.948304, 0.484190),
                      Model.SE = c(2.5932410, 1.4448189))
tabdata$Study <- "UKB"
metadata <- tabdata[!is.na(tabdata$Model.Beta) & tabdata$Ethnicity %in% c("Black", "Asian"),]
metadata <- rbind(metadata[c("Study", "Ethnicity", "Sex", "Model.Beta", "Model.SE")], gnhdata[c("Study", "Ethnicity", "Sex", "Model.Beta", "Model.SE")])

# Meta-analyse the model output (difference in age of T2D diagnosis per additional allele (females) / carriers vs non-carriers (males))
myresults <- data.frame(matrix(NA, nrow = 2, ncol = 9))
colnames(myresults) <- c("Sex", "Beta", "SE", "P", "Q", "I2", "hetP", "df", "tau2")
myresults$Sex <- c("Male", "Female")
for (i in 1:nrow(myresults)) {
  subdata <- metadata[metadata$Sex == myresults$Sex[i],]
  meta <- rma(yi = Model.Beta, sei = Model.SE, data = subdata, method = "REML")
  myresults$Beta[i] <- meta$beta[,1]
  myresults$SE[i] <- meta$se
  myresults$P[i] <- meta$pval
  myresults$Q[i] <- meta$QE
  myresults$I2[i] <- meta$I2
  myresults$hetP[i] <- meta$QEp
  myresults$df[i] <- meta$k - 1
  myresults$tau2[i] <- meta$tau2
  if (myresults$Sex[i] == "Male") {
    metam <- meta
  } else {
    metaf <- meta
  }
}

write.table(myresults, file = "meta_T2D_age_after2011.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload meta_T2D_age_after2011.txt")

tabdata <- tabdata[tabdata$Ethnicity %in% c("Black", "Asian"),]
tabdata$N.0 <- tabdata$N.1 <- tabdata$N.2 <- NA
for (ethnicity in c("Black", "Asian")) {
  for (sex in c("Male", "Female")) {
    tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex,]$N.0 <- tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex & tabdata$Genotype == 0,]$N
    tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex,]$N.1 <- tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex & tabdata$Genotype == 1,]$N
    if (sex == "Female") {
      tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex,]$N.2 <- tabdata[tabdata$Ethnicity == ethnicity & tabdata$Sex == sex & tabdata$Genotype == 2,]$N
    }
  }
}
tabdata <- tabdata[!is.na(tabdata$Model.Beta),]
tabdata <- rbind(tabdata[c("Study", "Ethnicity", "Sex", "N.0", "N.1", "N.2", "Model.Beta", "Model.SE")], gnhdata[c("Study", "Ethnicity", "Sex", "N.0", "N.1", "N.2", "Model.Beta", "Model.SE")])
tabdata$label <- paste0(tabdata$Study, " ", tabdata$Ethnicity)
tabdata$N.0 <- prettyNum(tabdata$N.0, big.mark = ",", scientific = FALSE)

tabdata[tabdata$N.1 < 5 & tabdata$N.1 != 0,]$N.1 <- "<5"
tabdata[!is.na(tabdata$N.2) & tabdata$N.2 < 5 & tabdata$N.2 != 0,]$N.2 <- "<5"

width <- 1100*reso/72
height <- 400*reso/72
plotdata <- tabdata[tabdata$Sex == "Male",]
png("forestplot_meta_T2D_age_male_after2011.png", width, height, res = reso)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$Model.Beta, sei = plotdata$Model.SE, slab = unique(plotdata$label),
                   header = "Ethnicity", xlab = "Difference in age of T2D diagnosis (years)", ylim = c(-0.5, 6), xlim = c(-34, 26), cex = 1.7, col = cbPalette[c(6:7,4)],
                   digits = 1)
text(mean(c(-21, -12)), 6, "No. of participants", cex = 1.7, font = 2)
text(c(-21, -12), c(5.05, 5), c("No mutations", "Hemizygote"), cex = 1.7, font = 2)
segments(-21-4.2, 5.5, -12+4.2, 5.5)
text(-21, rev(metaplot$rows), paste0(plotdata$N.0), col = rep(c(cbPalette[c(6:7,4)]), times = 4), cex = 1.7)
text(-12, rev(metaplot$rows), paste0(plotdata$N.1), col = rep(c(cbPalette[c(6:7,4)]), times = 4), cex = 1.7)
addpoly(metam, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(metaplot$xlim[1], 0, pos = 4, cex = 1.7, bquote(paste(bold(.("Meta-analysis")))))
text(metaplot$xlim[1], -0.5, pos = 4, cex = 1.7, bquote(paste(I^2, " = ", .(fmtx(metam$I2, digits = 1)), "%, ", p[heterogeneity],
                                                              .(fmtp(metam$QEp, digits = 2, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)))))
dev.off()

plotdata <- tabdata[tabdata$Sex == "Female",]
png("forestplot_meta_T2D_age_female_after2011.png", 1300, 400)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$Model.Beta, sei = plotdata$Model.SE, slab = unique(plotdata$label),
                   header = "Ethnicity", xlab = "Difference in age of T2D diagnosis (years)", ylim = c(-0.5, 6), xlim = c(-36, 18), cex = 1.7, col = cbPalette[c(6:7,4)],
                   digits = 1)
text(-19, 6, "No. of participants", cex = 1.7, font = 2)
text(c(-26, -19, -12), c(5.05, 5, 5), c("No mutations", "Heterozygote", "Homozygote"), cex = 1.7, font = 2)
segments(-26-3.2, 5.5, -12+3.2, 5.5)
text(-26, rev(metaplot$rows), paste0(plotdata$N.0), col = rep(c(cbPalette[c(6:7,4)]), times = 4), cex = 1.7)
text(-19, rev(metaplot$rows), paste0(plotdata$N.1), col = rep(c(cbPalette[c(6:7,4)]), times = 4), cex = 1.7)
text(-12, rev(metaplot$rows), paste0(plotdata$N.2), col = rep(c(cbPalette[c(6:7,4)]), times = 4), cex = 1.7)
addpoly(metaf, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(metaplot$xlim[1], 0, pos = 4, cex = 1.7, bquote(paste(bold(.("Meta-analysis")))))
text(metaplot$xlim[1], -0.5, pos = 4, cex = 1.7, bquote(paste(I^2, " = ", .(fmtx(metaf$I2, digits = 1)), "%, ", p[heterogeneity],
                                                              .(fmtp(metaf$QEp, digits = 2, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)))))
dev.off()

system("dx upload forestplot_meta_T2D_age_*_after2011.png")

### Generate variables required for QDiabetes risk scores A and C ###

# Ethnic groups based on QDiabetes definition/groupings
alldata$ethnic_QDiabetes <- alldata$ethnicity
alldata[alldata$ethnicity == "White",]$ethnic_QDiabetes <- "WhiteNA"
alldata[alldata$ethnicity == "Any other Asian background",]$ethnic_QDiabetes <- "OtherAsian"
alldata[alldata$ethnicity == "Caribbean",]$ethnic_QDiabetes <- "BlackCaribbean"
alldata[alldata$ethnicity == "African",]$ethnic_QDiabetes <- "BlackAfrican"
alldata[!(alldata$ethnic_QDiabetes %in% c("WhiteNA", "Indian", "Pakistani", "Bangladeshi", "OtherAsian", "BlackCaribbean", "BlackAfrican", "Chinese")),]$ethnic_QDiabetes <- "Other"

alldata[alldata$Sex == "Male",]$gest_diabetes <- FALSE
alldata[alldata$Sex == "Male",]$PCOS <- FALSE

# Keep only individuals without diabetes at baseline and that have the variables NECESSARY for all scores A, B + C
subdata <- alldata[alldata$diabetes_loose == 0 & !is.na(alldata$BMI) & !is.na(alldata$smoke_status) & !is.na(alldata$TDI),]

# Subset to individuals with baseline HbA1c measure and HbA1c < 48mmol/mol - so can apply both scores A + C
subdata <- subdata[!is.na(subdata$HbA1c) & subdata$HbA1c < 48,]

## Calculate QDiabetes score A
subdata$QDiabetes_score_A <- QDR2018A(sex = subdata$Sex, age = subdata$age, bmi = subdata$BMI, ethn = subdata$ethnic_QDiabetes, smoke = subdata$smoke_status, tds = subdata$TDI,
                                      fhdm = subdata$fam_hist_diab, htn = subdata$high_blood_pres, cvd = subdata$CVD, gdm = subdata$gest_diabetes, pcos = subdata$PCOS,
                                      learn = subdata$learn_disability, psy = subdata$schiz_bipolar, ster = subdata$steroid, stat = subdata$statin, apsy = subdata$antipsychotic)

# Identify and keep only individuals at high 10-year risk using QDiabetes score A
subdata$high_risk_QDiabetes_A <- 0
subdata[subdata$QDiabetes_score_A >= 5.6,]$high_risk_QDiabetes_A <- 1
highdata <- subdata[subdata$high_risk_QDiabetes_A == 1,]

# Identify the percentage of fasted individuals without diabetes at baseline with high-risk score A that have FG 5.5-6.9mmol/L - for high-risk threshold calculation for scores B + C
fastdata <- highdata[!is.na(highdata$Fasting) & highdata$Fasting > 5 & highdata$Fasting <= 24 & !is.na(highdata$Glucose),]
fg_percent <- nrow(fastdata[fastdata$Glucose >= 5.5 & fastdata$Glucose < 7,])/nrow(fastdata)*100
fg_percent <- round(fg_percent)

## Calculate QDiabetes score C
highdata$QDiabetes_score_C <- QDR2018C(sex = highdata$Sex, age = highdata$age, bmi = highdata$BMI, ethn = highdata$ethnic_QDiabetes, smoke = highdata$smoke_status, tds = highdata$TDI,
                                       fhdm = highdata$fam_hist_diab, htn = highdata$high_blood_pres, cvd = highdata$CVD, gdm = highdata$gest_diabetes, pcos = highdata$PCOS,
                                       learn = highdata$learn_disability, psy = highdata$schiz_bipolar, ster = highdata$steroid, stat = highdata$statin, apsy = highdata$antipsychotic,
                                       hba1c = highdata$HbA1c)

# Determine UK Biobank-specific high-risk threshold for score C
risk_threshold_C <- quantile(highdata$QDiabetes_score_C, probs = 1-(fg_percent/100))

# Identify individuals at high 10-year risk using QDiabetes score C
highdata$high_risk_QDiabetes_C <- 0
highdata[highdata$QDiabetes_score_C >= risk_threshold_C,]$high_risk_QDiabetes_C <- 1

# Subset the dataframe to only Black and Asian ethnic groups with their respective genotypes labelled
highdata <- highdata[highdata$ethnic_group %in% c("Black", "Asian"),]
highdata$ethnic_group <- factor(highdata$ethnic_group, levels = c("Black", "Asian"))
highdata$genotype <- NA
highdata[highdata$ethnic_group == "Black",]$genotype <- highdata[highdata$ethnic_group == "Black",]$`23:154536002:C:T`
highdata[highdata$ethnic_group == "Asian",]$genotype <- highdata[highdata$ethnic_group == "Asian",]$`23:154534419:G:A`
highdata <- highdata[!is.na(highdata$genotype),]

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
highdata[highdata$Sex == "Male" & highdata$genotype == 2,]$genotype <- 1

## Find characteristics to use for example male IDs of Black ethnicity - based on UK Biobank characteristics
subdata1 <- highdata[highdata$ethnic_group == "Black" & highdata$Sex == "Male",]
subdata1 <- subdata1[subdata1$diabetes_strict_inc == 1 & subdata1$t2d_anyage == 1,]

# Determine mean HbA1c values for carriers and non-carriers with similar QDiabetes-score A
se <- function(x) sqrt(var(x, na.rm = TRUE)/length(x[!is.na(x)]))

hba1c_non_carrier_mean <- mean(subdata1[subdata1$genotype == 0 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)
hba1c_non_carrier_lci <- round(hba1c_non_carrier_mean - (1.96*se(subdata1[subdata1$genotype == 0 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)), digits = 1)
hba1c_non_carrier_uci <- round(hba1c_non_carrier_mean + (1.96*se(subdata1[subdata1$genotype == 0 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)), digits = 1)
nrow(subdata1[subdata1$genotype == 0 & subdata1$QDiabetes_score_A >= 40,])
max(subdata1[subdata1$genotype == 0 & subdata1$QDiabetes_score_A >= 40,]$QDiabetes_score_A)

hba1c_carrier_mean <- mean(subdata1[subdata1$genotype == 1 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)
hba1c_carrier_lci <- round(hba1c_carrier_mean - (1.96*se(subdata1[subdata1$genotype == 1 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)), digits = 1)
hba1c_carrier_uci <- round(hba1c_carrier_mean + (1.96*se(subdata1[subdata1$genotype == 1 & subdata1$QDiabetes_score_A >= 40,]$HbA1c)), digits = 1)
nrow(subdata1[subdata1$genotype == 1 & subdata1$QDiabetes_score_A >= 40,])
max(subdata1[subdata1$genotype == 1 & subdata1$QDiabetes_score_A >= 40,]$QDiabetes_score_A)

## Simulate QDiabetes score C for two example 40 year-old males with same characteristics but differing HbA1c levels
non_carrier_HbA1c <- round(hba1c_non_carrier_mean, digits = 1)
non_carrier_C <- QDR2018C(sex = "Male", age = 40, bmi = 31, ethn = "BlackAfrican", smoke = "Moderate", tds = 3,
                          fhdm = 1, htn = 1, cvd = 0, gdm = FALSE, pcos = FALSE, learn = 0, psy = 0, ster = 0, stat = 1, apsy = 0,
                          hba1c = non_carrier_HbA1c)

carrier_HbA1c <- round(hba1c_carrier_mean, digits = 1)
carrier_C <- QDR2018C(sex = "Male", age = 40, bmi = 31, ethn = "BlackAfrican", smoke = "Moderate", tds = 3,
                      fhdm = 1, htn = 1, cvd = 0, gdm = FALSE, pcos = FALSE, learn = 0, psy = 0, ster = 0, stat = 1, apsy = 0,
                      hba1c = carrier_HbA1c)

## Generate QDiabetes score C for varying HbA1c values for single example 40 year-old male
example_scoreA <- QDR2018A(sex = "Male", age = 40, bmi = 31, ethn = "BlackAfrican", smoke = "Moderate", tds = 3,
                           fhdm = 1, htn = 1, cvd = 0, gdm = FALSE, pcos = FALSE, learn = 0, psy = 0, ster = 0, stat = 1, apsy = 0)

hba1cvals <- seq(15, 47.9, by = 0.1)
plotdata <- data.frame(matrix(NA, nrow = length(hba1cvals), ncol = 2))
colnames(plotdata) <- c("HbA1c", "score_C")
plotdata$HbA1c <- hba1cvals
for (i in 1:nrow(plotdata)) {
  plotdata$score_C[i] <- QDR2018C(sex = "Male", age = 40, bmi = 31, ethn = "BlackAfrican", smoke = "Moderate", tds = 3,
                                  fhdm = 1, htn = 1, cvd = 0, gdm = FALSE, pcos = FALSE,
                                  learn = 0, psy = 0, ster = 0, stat = 1, apsy = 0,
                                  hba1c = plotdata$HbA1c[i])
}

# Add font needed for man symbol for plotting example individuals
system("dx download /#####/wmpeople1.TTF")
font_add("wmpeople1", "wmpeople1.TTF")
showtext_auto()

colors <- c("Individual 1" = cbPalette[3], "Individual 2" = cbPalette[2])
png("QDiabetes_C_diff_HbA1c.png", 1200, 800)
ggplot(plotdata, aes(x = HbA1c, y = score_C)) +
  geom_point(size = 1) + geom_line() + scale_x_continuous(sec.axis = sec_axis(transform = ~./10.929 + 2.15, name = "HbA1c (%)")) +
  geom_vline(xintercept = c(42, non_carrier_HbA1c, carrier_HbA1c), col = c("grey50", cbPalette[3:2]), lwd = 1, lty = c(2,1,1)) +
  annotate("rect", xmin = hba1c_non_carrier_lci, xmax = hba1c_non_carrier_uci, ymin = -Inf, ymax = Inf, alpha = 0.15, fill = cbPalette[3]) +
  annotate("rect", xmin = hba1c_carrier_lci, xmax = hba1c_carrier_uci, ymin = -Inf, ymax = Inf, alpha = 0.15, fill = cbPalette[2]) +
  geom_hline(yintercept = example_scoreA, col = "grey50", lty = 1, lwd = 1) +
  geom_text(aes(x = non_carrier_HbA1c, y = non_carrier_C, col = "Individual 1"), label = "p", family = "wmpeople1", size = 10) +
  geom_text(aes(x = carrier_HbA1c, y = carrier_C, col = "Individual 2"), label = "p", family = "wmpeople1", size = 10) +
  scale_color_manual(values = colors) +
  ylab("10-year risk (%)") + xlab("HbA1c (mmol/mol)") + labs(color = "") +
  annotate("text", x = 15, y = example_scoreA + 2, label = paste0("QDiabetes-2018 score A = ", round(example_scoreA, digits = 1), "%"), col = "grey50", size = 6, hjust = 0) +
  annotate("text", x = c(non_carrier_HbA1c, carrier_HbA1c, 42), y = 0, label = c("No mutations", "Hemizygote", "Prediabetes"), col = c(cbPalette[3:2], "grey50"), size = 6, hjust = 0, vjust = -1, angle = 90) +
  annotate("text", x = non_carrier_HbA1c, y = non_carrier_C, label = paste0(round(non_carrier_C, digits = 1), "%"), col = cbPalette[3], size = 6, hjust = -0.25, vjust = 0) +
  annotate("text", x = carrier_HbA1c, y = carrier_C, label = paste0(round(carrier_C, digits = 1), "%"), col = cbPalette[2], size = 6, hjust = -0.25, vjust = 0) +
  theme_bw() + theme(text = element_text(size = 32))
dev.off()

# Calculate mean difference in QDiabetes score C risk between carriers and non-carriers - based on mean HbA1c levels
plotdata[plotdata$HbA1c == round(hba1c_non_carrier_mean, digits = 1),]$score_C
plotdata[plotdata$HbA1c == round(hba1c_carrier_mean, digits = 1),]$score_C

## Re-do above plot but with mean/95% CIs taken from IDs with similar risk variables (matched IDs)

# Truncate QDiabetes score A covariates where required (+ would usually happen in corresponding function)
if (nrow(subdata1[subdata1$BMI < 20,]) > 0) {
  subdata1[subdata1$BMI < 20,]$BMI <- 20
}
if (nrow(subdata1[subdata1$BMI > 40,]) > 0) {
  subdata1[subdata1$BMI > 40,]$BMI <- 40
}

# Add example individuals into dataframe to match into subclasses with participants
newdata <- data.frame(Sex = "Male", age = 40, BMI = 31, ethnic_QDiabetes = "BlackAfrican", smoke_status = "Moderate", TDI = 3,
                      fam_hist_diab = 1, high_blood_pres = 1, CVD = 0, learn_disability = 0, schiz_bipolar = 0, steroid = 0, statin = 1, antipsychotic = 0,
                      genotype = 0:1, ID = c("non_carrier", "carrier"), HbA1c = NA)
newdata <- rbind(newdata, subdata1[colnames(subdata1) %in% colnames(newdata)])

## Subclass matching - using 4 subclasses (then all N > 5)
m.out3 <- matchit(genotype ~ age + BMI + ethnic_QDiabetes + smoke_status + TDI + fam_hist_diab + high_blood_pres + CVD +
                    learn_disability + schiz_bipolar + steroid + statin + antipsychotic, data = newdata, method = "subclass", distance = "glm", subclass = 4)

# Pull-out QDiabetes A and C scores for matched groups of IDs
subclassdata <- data.frame(m.out3$subclass)
subclassdata <- merge(newdata["ID"], subclassdata, by = "row.names")
newdata <- merge(newdata, subclassdata[c("ID", "m.out3.subclass")], by = "ID")

non_carrier_subclass <- newdata[newdata$ID == "non_carrier",]$m.out3.subclass
non_carrier_sub_HbA1c_mean <- mean(newdata[newdata$m.out3.subclass == non_carrier_subclass & newdata$genotype == 0 & newdata$ID != "non_carrier",]$HbA1c)
non_carrier_sub_HbA1c_lci <- round(non_carrier_sub_HbA1c_mean - (1.96*se(newdata[newdata$m.out3.subclass == non_carrier_subclass & newdata$genotype == 0 & newdata$ID != "non_carrier",]$HbA1c)), digits = 1)
non_carrier_sub_HbA1c_uci <- round(non_carrier_sub_HbA1c_mean + (1.96*se(newdata[newdata$m.out3.subclass == non_carrier_subclass & newdata$genotype == 0 & newdata$ID != "non_carrier",]$HbA1c)), digits = 1)
non_carrier_sub_HbA1c_mean <- round(non_carrier_sub_HbA1c_mean, digits = 1)
nrow(newdata[newdata$m.out3.subclass == non_carrier_subclass & newdata$genotype == 0 & newdata$ID != "non_carrier",])

carrier_subclass <- newdata[newdata$ID == "carrier",]$m.out3.subclass
carrier_sub_HbA1c_mean <- mean(newdata[newdata$m.out3.subclass == carrier_subclass & newdata$genotype == 1 & newdata$ID != "carrier",]$HbA1c)
carrier_sub_HbA1c_lci <- round(carrier_sub_HbA1c_mean - (1.96*se(newdata[newdata$m.out3.subclass == carrier_subclass & newdata$genotype == 1 & newdata$ID != "carrier",]$HbA1c)), digits = 1)
carrier_sub_HbA1c_uci <- round(carrier_sub_HbA1c_mean + (1.96*se(newdata[newdata$m.out3.subclass == carrier_subclass & newdata$genotype == 1 & newdata$ID != "carrier",]$HbA1c)), digits = 1)
carrier_sub_HbA1c_mean <- round(carrier_sub_HbA1c_mean, digits = 1)
nrow(newdata[newdata$m.out3.subclass == carrier_subclass & newdata$genotype == 1 & newdata$ID != "carrier",])

mean_non_carrier_C <- plotdata[plotdata$HbA1c == round(non_carrier_sub_HbA1c_mean, digits = 1),]$score_C
mean_carrier_C <- plotdata[plotdata$HbA1c == round(carrier_sub_HbA1c_mean, digits = 1),]$score_C
png("QDiabetes_C_diff_HbA1c_match.png", 1200, 800)
ggplot(plotdata, aes(x = HbA1c, y = score_C)) +
  geom_point(size = 1) + geom_line() + scale_x_continuous(sec.axis = sec_axis(transform = ~./10.929 + 2.15, name = "HbA1c (%)")) +
  geom_vline(xintercept = c(42, non_carrier_sub_HbA1c_mean, carrier_sub_HbA1c_mean), col = c("grey50", cbPalette[3:2]), lwd = 1, lty = c(2,1,1)) +
  annotate("rect", xmin = non_carrier_sub_HbA1c_lci, xmax = non_carrier_sub_HbA1c_uci, ymin = -Inf, ymax = Inf, alpha = 0.15, fill = cbPalette[3]) +
  annotate("rect", xmin = carrier_sub_HbA1c_lci, xmax = carrier_sub_HbA1c_uci, ymin = -Inf, ymax = Inf, alpha = 0.15, fill = cbPalette[2]) +
  geom_hline(yintercept = example_scoreA, col = "grey50", lty = 1, lwd = 1) +
  geom_text(aes(x = non_carrier_HbA1c, y = non_carrier_C, col = "Individual 1"), label = "p", family = "wmpeople1", size = 10) +
  geom_text(aes(x = carrier_HbA1c, y = carrier_C, col = "Individual 2"), label = "p", family = "wmpeople1", size = 10) +
  scale_color_manual(values = colors) +
  ylab("10-year risk (%)") + xlab("HbA1c (mmol/mol)") + labs(color = "") +
  annotate("text", x = 15, y = example_scoreA + 2, label = paste0("QDiabetes-2018 score A = ", round(example_scoreA, digits = 1), "%"), col = "grey50", size = 6, hjust = 0) +
  annotate("text", x = c(non_carrier_sub_HbA1c_mean, carrier_sub_HbA1c_mean, 42), y = 0, label = c("No mutations", "Hemizygote", "Prediabetes"), col = c(cbPalette[3:2], "grey50"), size = 6, hjust = 0, vjust = -1, angle = 90) +
  annotate("text", x = non_carrier_sub_HbA1c_mean, y = 66.2, label = "66.2%", col = cbPalette[3], size = 6, hjust = -0.25, vjust = 1) +
  annotate("text", x = carrier_sub_HbA1c_mean, y = 17.6, label = "17.6%", col = cbPalette[2], size = 6, hjust = -0.25, vjust = 1) +
  theme_bw() + theme(text = element_text(size = 32))
dev.off()

# Calculate mean difference in QDiabetes score C risk between carriers and non-carriers - based on mean HbA1c levels
plotdata[plotdata$HbA1c == round(non_carrier_sub_HbA1c_mean, digits = 1),]$score_C
plotdata[plotdata$HbA1c == round(carrier_sub_HbA1c_mean, digits = 1),]$score_C

## Match groups of Black males across genotypes based on their QDiabetes score A covariates

# Check initial imbalance in QDiabetes score A covariates across genotypes
# Note: sex, gestational diabetes and PCOS covariates not used here as looking at males
m.out0 <- matchit(genotype ~ age + BMI + ethnic_QDiabetes + smoke_status + TDI + fam_hist_diab + high_blood_pres + CVD +
                    learn_disability + schiz_bipolar + steroid + statin + antipsychotic, data = subdata1, method = NULL, distance = "glm")
summary(m.out0)

# Matching - uisng 1:1 nearest neighbor propensity score matching without replacement
m.out1 <- matchit(genotype ~ age + BMI + ethnic_QDiabetes + smoke_status + TDI + fam_hist_diab + high_blood_pres + CVD +
                    learn_disability + schiz_bipolar + steroid + statin + antipsychotic, data = subdata1, method = "nearest", distance = "glm")

# Pull-out QDiabetes A and C scores for matched groups of IDs
subclassdata <- data.frame(m.out1$subclass)
subclassdata <- merge(subdata1["ID"], subclassdata, by = "row.names")
subdata1 <- merge(subdata1, subclassdata[c("ID", "m.out1.subclass")], by = "ID")

plotdata <- data.frame(matrix(NA, ncol = 4, nrow = 2*2*max(as.numeric(subclassdata$m.out1.subclass), na.rm = TRUE)))
colnames(plotdata) <- c("subclass", "genotype", "Qdiabetes_score", "value")
plotdata$subclass <- rep(1:max(as.numeric(subclassdata$m.out1.subclass), na.rm = TRUE), each = 2*2)
plotdata$genotype <- rep(0:1, each = 2)
plotdata$Qdiabetes_score <- c("A", "C")
for (i in 1:nrow(plotdata)) {
  subplotdata <- subdata1[!is.na(subdata1$m.out1.subclass) & subdata1$m.out1.subclass == plotdata$subclass[i] & subdata1$genotype == plotdata$genotype[i],]
  if (plotdata$Qdiabetes_score[i] == "A") {
    plotdata$value[i] <- subplotdata$QDiabetes_score_A
  } else {
    plotdata$value[i] <- subplotdata$QDiabetes_score_C
  }
}
plotdata$genotype <- factor(plotdata$genotype, levels = 0:1, labels = c("No mutations", "Hemizygote"))

# Plot the range of QDiabetes A and C scores for the matched pairs of individuals
png("qdiabetes_pairs.png", 1200, 800)
ggplot(plotdata, aes(x = Qdiabetes_score, y = value, group = factor(subclass), col = factor(subclass))) +
  geom_point(size = 5, position = position_dodge(0.5)) + facet_grid(. ~ genotype) +
  geom_line(position = position_dodge(0.5)) +
  ylab("10-year risk (%)") + xlab("QDiabetes risk score") +
  labs(col = "Matched pair", pch = "Genotype", lty = "Genotype") +
  scale_y_continuous(breaks = seq(0, 100, by = 10), minor_breaks = seq(0, 100, 10)) +
  theme_bw() + theme(text = element_text(size = 32),
                     panel.grid.minor = element_line(colour = "darkgrey", linewidth = 0.5), panel.grid.major = element_line(colour = "darkgrey", linewidth = 0.5))
dev.off()

## Subclass matching - using 4 subclasses (then all N > 5)
m.out3 <- matchit(genotype ~ age + BMI + ethnic_QDiabetes + smoke_status + TDI + fam_hist_diab + high_blood_pres + CVD +
                    learn_disability + schiz_bipolar + steroid + statin + antipsychotic, data = subdata1, method = "subclass", distance = "glm", subclass = 4)

summary(m.out3, subclass = TRUE)

# Assess balance after subclassification + produce love plot over aggregate subclasses
s <- summary(m.out3, subclass = TRUE)
png("subclass_match_loveplot.png", 800, 800)
plot(s, var.order = "unmatched", abs = FALSE)
dev.off()

# Density plots for QDiabetes variables for aggregate subclasses
png("subclass_match_density_1.png", 800, 800)
plot(m.out3, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ age + BMI + ethnic_QDiabetes)
dev.off()
png("subclass_match_density_2.png", 800, 800)
plot(m.out3, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ smoke_status + TDI + fam_hist_diab)
dev.off()
png("subclass_match_density_3.png", 800, 800)
plot(m.out3, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ high_blood_pres + CVD + learn_disability)
dev.off()
png("subclass_match_density_4.png", 800, 800)
plot(m.out3, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ schiz_bipolar + steroid + statin)
dev.off()
png("subclass_match_density_5.png", 800, 800)
plot(m.out3, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ antipsychotic)
dev.off()

# Pull-out QDiabetes A and C scores for matched groups of IDs
subclassdata <- data.frame(m.out3$subclass)
subclassdata <- merge(subdata1["ID"], subclassdata, by = "row.names")
subdata1 <- merge(subdata1, subclassdata[c("ID", "m.out3.subclass")], by = "ID")

# Summarise matched groups
groupdata <- data.frame(matrix(NA, ncol = 41, nrow = 4*2))
colnames(groupdata) <- c("Group", "Genotype", "N", "Age.Mean", "Age.SD", "BMI.Mean", "BMI.SD",
                         "Ethnic.African.N", "Ethnic.African.Percent", "Ethnic.Caribbean.N", "Ethnic.Caribbean.Percent",
                         "Ethnic.Other.N", "Ethnic.Other.Percent", "Smoke.Non.N", "Smoke.Non.Percent",
                         "Smoke.Ex.N", "Smoke.Ex.Percent", "Smoke.Light.N", "Smoke.Light.Percent",
                         "Smoke.Mod.N", "Smoke.Mod.Percent", "Smoke.Heavy.N", "Smoke.Heavy.Percent",
                         "TDI.Mean", "TDI.SD", "Fam.Hist.Diab.N", "Fam.Hist.Diab.Percent", "Hypert.N", "Hypert.Percent", "CVD.N", "CVD.Percent",
                         "Learn.Dis.N", "Learn.Dis.Percent", "Schiz.Bipolar.N", "Schiz.Bipolar.Percent", "Steroid.N", "Steroid.Percent",
                         "Statin.N", "Statin.Percent", "Antipsy.N", "Antipsy.Percent")
groupdata$Group <- rep(1:4, each = 2)
groupdata$Genotype <- 0:1
for (i in 1:nrow(groupdata)) {
  gpsubdata <- subdata1[subdata1$m.out3.subclass == groupdata$Group[i] & subdata1$genotype == groupdata$Genotype[i],]
  groupdata$N[i] <- length(unique(gpsubdata$ID))
  groupdata$Age.Mean[i] <- mean(gpsubdata$age)
  groupdata$Age.SD[i] <- sd(gpsubdata$age)
  groupdata$BMI.Mean[i] <- mean(gpsubdata$BMI)
  groupdata$BMI.SD[i] <- sd(gpsubdata$BMI)
  
  groupdata$Ethnic.African.N[i] <- length(unique(gpsubdata[gpsubdata$ethnic_QDiabetes == "BlackAfrican",]$ID))
  groupdata$Ethnic.African.Percent[i] <- groupdata$Ethnic.African.N[i]/groupdata$N[i]*100
  groupdata$Ethnic.Caribbean.N[i] <- length(unique(gpsubdata[gpsubdata$ethnic_QDiabetes == "BlackCaribbean",]$ID))
  groupdata$Ethnic.Caribbean.Percent[i] <- groupdata$Ethnic.Caribbean.N[i]/groupdata$N[i]*100
  groupdata$Ethnic.Other.N[i] <- length(unique(gpsubdata[gpsubdata$ethnic_QDiabetes == "Other",]$ID))
  groupdata$Ethnic.Other.Percent[i] <- groupdata$Ethnic.Other.N[i]/groupdata$N[i]*100
  
  groupdata$Smoke.Non.N[i] <- length(unique(gpsubdata[gpsubdata$smoke_status == "Non",]$ID))
  groupdata$Smoke.Non.Percent[i] <- groupdata$Smoke.Non.N[i]/groupdata$N[i]*100
  groupdata$Smoke.Ex.N[i] <- length(unique(gpsubdata[gpsubdata$smoke_status == "Ex",]$ID))
  groupdata$Smoke.Ex.Percent[i] <- groupdata$Smoke.Ex.N[i]/groupdata$N[i]*100
  groupdata$Smoke.Light.N[i] <- length(unique(gpsubdata[gpsubdata$smoke_status == "Light",]$ID))
  groupdata$Smoke.Light.Percent[i] <- groupdata$Smoke.Light.N[i]/groupdata$N[i]*100
  groupdata$Smoke.Mod.N[i] <- length(unique(gpsubdata[gpsubdata$smoke_status == "Moderate",]$ID))
  groupdata$Smoke.Mod.Percent[i] <- groupdata$Smoke.Mod.N[i]/groupdata$N[i]*100
  groupdata$Smoke.Heavy.N[i] <- length(unique(gpsubdata[gpsubdata$smoke_status == "Heavy",]$ID))
  groupdata$Smoke.Heavy.Percent[i] <- groupdata$Smoke.Heavy.N[i]/groupdata$N[i]*100
  
  groupdata$TDI.Mean[i] <- mean(gpsubdata$TDI)
  groupdata$TDI.SD[i] <- sd(gpsubdata$TDI)
  
  groupdata$Fam.Hist.Diab.N[i] <- length(unique(gpsubdata[gpsubdata$fam_hist_diab == 1,]$ID))
  groupdata$Fam.Hist.Diab.Percent[i] <- groupdata$Fam.Hist.Diab.N[i]/groupdata$N[i]*100
  
  groupdata$Hypert.N[i] <- length(unique(gpsubdata[gpsubdata$high_blood_pres == 1,]$ID))
  groupdata$Hypert.Percent[i] <- groupdata$Hypert.N[i]/groupdata$N[i]*100
  
  groupdata$CVD.N[i] <- length(unique(gpsubdata[gpsubdata$CVD == 1,]$ID))
  groupdata$CVD.Percent[i] <- groupdata$CVD.N[i]/groupdata$N[i]*100
  
  groupdata$Learn.Dis.N[i] <- length(unique(gpsubdata[gpsubdata$learn_disability == 1,]$ID))
  groupdata$Learn.Dis.Percent[i] <- groupdata$Learn.Dis.N[i]/groupdata$N[i]*100
  
  groupdata$Schiz.Bipolar.N[i] <- length(unique(gpsubdata[gpsubdata$schiz_bipolar == 1,]$ID))
  groupdata$Schiz.Bipolar.Percent[i] <- groupdata$Schiz.Bipolar.N[i]/groupdata$N[i]*100
  
  groupdata$Steroid.N[i] <- length(unique(gpsubdata[gpsubdata$steroid == 1,]$ID))
  groupdata$Steroid.Percent[i] <- groupdata$Steroid.N[i]/groupdata$N[i]*100
  
  groupdata$Statin.N[i] <- length(unique(gpsubdata[gpsubdata$statin == 1,]$ID))
  groupdata$Statin.Percent[i] <- groupdata$Statin.N[i]/groupdata$N[i]*100
  
  groupdata$Antipsy.N[i] <- length(unique(gpsubdata[gpsubdata$antipsychotic == 1,]$ID))
  groupdata$Antipsy.Percent[i] <- groupdata$Antipsy.N[i]/groupdata$N[i]*100
}
write.table(groupdata, file = "matching_summary_risk_factors.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)

# Calculate the mean and 95% CI of QDiabetes A and C scores per subclass per genotype
plotdata <- data.frame(matrix(NA, ncol = 6, nrow = 2*2*max(as.numeric(subclassdata$m.out3.subclass))))
colnames(plotdata) <- c("subclass", "genotype", "Qdiabetes_score", "mean", "lci", "uci")
plotdata$subclass <- rep(1:max(as.numeric(subclassdata$m.out3.subclass)), each = 2*2)
plotdata$genotype <- rep(0:1, each = 2)
plotdata$Qdiabetes_score <- c("A", "C")
for (i in 1:nrow(plotdata)) {
  subplotdata <- subdata1[subdata1$m.out3.subclass == plotdata$subclass[i] & subdata1$genotype == plotdata$genotype[i],]
  if (plotdata$Qdiabetes_score[i] == "A") {
    subplotdata$score <- subplotdata$QDiabetes_score_A
  } else {
    subplotdata$score <- subplotdata$QDiabetes_score_C
  }
  plotdata$mean[i] <- mean(subplotdata$score)
  plotdata$lci[i] <- mean(subplotdata$score) - (1.96*se(subplotdata$score))
  plotdata$uci[i] <- mean(subplotdata$score) + (1.96*se(subplotdata$score))
}
plotdata$genotype <- factor(plotdata$genotype, levels = 0:1, labels = c("No mutations", "Hemizygote"))
plotdata$subclass <- factor(plotdata$subclass, levels = 1:4, labels = c("Low risk", "Moderate risk", "High risk", "Very high risk"))

# Plot the range of QDiabetes A and C scores for the matched subclasses of individuals
ann_text <- data.frame(Qdiabetes_score = 1.5, mean = 55, lab = "Score C: Score A + HbA1c", subclass = 1, genotype = factor("Hemizygote", levels = c("No mutations", "Hemizygote")))
png("qdiabetes_subclass.png", 1200, 800)
ggplot(plotdata, aes(x = Qdiabetes_score, y = mean, group = factor(subclass), col = factor(subclass))) +
  geom_point(size = 5, position = position_dodge(0.5)) + facet_grid(. ~ genotype) +
  geom_line(position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0.3, position = position_dodge(0.5)) +
  ylab("10-year risk (%)") + xlab("QDiabetes-2018 risk score") +
  labs(col = "Matching group") + geom_label(data = ann_text, label = "Score C: Score A + HbA1c", col = "black", size = 7) +
  scale_y_continuous(breaks = seq(0, 100, by = 10), minor_breaks = seq(0, 100, 10)) + scale_color_manual(values = cbPalette[c(2:4,8)]) +
  theme_bw() + theme(text = element_text(size = 32),
                     panel.grid.minor = element_line(colour = "darkgrey", linewidth = 0.5), panel.grid.major = element_line(colour = "darkgrey", linewidth = 0.5))
dev.off()

# Make violin plots of above matched results
plotdata1 <- subdata1[c("m.out3.subclass", "genotype", "QDiabetes_score_A")]
plotdata1$score <- "A"
colnames(plotdata1)[colnames(plotdata1) == "QDiabetes_score_A"] <- "value"
plotdata2 <- subdata1[c("m.out3.subclass", "genotype", "QDiabetes_score_C")]
plotdata2$score <- "C"
colnames(plotdata2)[colnames(plotdata2) == "QDiabetes_score_C"] <- "value"
plotdata <- rbind(plotdata1, plotdata2)
plotdata$N <- NA
for (i in 1:nrow(plotdata)) {
  plotdata$N[i] <- nrow(plotdata[plotdata$m.out3.subclass == plotdata$m.out3.subclass[i] & plotdata$genotype == plotdata$genotype[i],])/2
}
plotdata$genotype <- factor(plotdata$genotype, levels = 0:1, labels = c("No mutations", "Hemizygote"))
plotdata2 <- plotdata
plotdata2[plotdata2$N < 10,]$value <- 1000

png("qdiabetes_subclass_violin.png", 1400, 800)
ggplot(plotdata[plotdata$N >= 10,], aes(x = score, y = value, group = interaction(factor(m.out3.subclass), score))) +
  geom_violin(data = plotdata2, aes(fill = factor(m.out3.subclass)), position = position_dodge(0.8)) + facet_grid(. ~ genotype) +
  geom_dotplot(data = plotdata[plotdata$N < 10,], aes(fill = factor(m.out3.subclass)), binaxis = "y", stackdir = "center", dotsize = 0.5, stackratio = 1.5, position = position_dodge(0.8)) +
  geom_boxplot(width = 0.1, position = position_dodge(0.8), fill = "white") + ylab("10-year risk (%)") + xlab("QDiabetes-2018 risk score") + labs(fill = "Subclass") +
  scale_y_continuous(breaks = seq(0, 100, by = 10), minor_breaks = seq(0, 100, 10), limits = range(plotdata$value)) +
  theme_bw() + theme(text = element_text(size = 32), panel.grid.minor = element_line(colour = "darkgrey", linewidth = 0.5), panel.grid.major = element_line(colour = "darkgrey", linewidth = 0.5))
dev.off()

## Subclass matching - using 4 subclasses (then all N > 5) - but match by QDiabetes A score itself
m.out4 <- matchit(genotype ~ QDiabetes_score_A, data = subdata1, method = "subclass", distance = "glm", subclass = 4)

summary(m.out4, subclass = TRUE)

# Assess balance after subclassification + produce love plot over aggregate subclasses
s <- summary(m.out4, subclass = TRUE)
png("subclass_match_scoreA_loveplot.png", 800, 800)
plot(s, var.order = "unmatched", abs = FALSE)
dev.off()

# Density plot for QDiabetes score A for aggregate subclasses
png("subclass_match_scoreA_density.png", 800, 800)
plot(m.out4, type = "density", interactive = FALSE, subclass = FALSE, which.xs = ~ QDiabetes_score_A)
dev.off()

# Pull-out QDiabetes A and C scores for matched groups of IDs
subclassdata <- data.frame(m.out4$subclass)
subclassdata <- merge(subdata1["ID"], subclassdata, by = "row.names")
subdata1 <- merge(subdata1, subclassdata[c("ID", "m.out4.subclass")], by = "ID")

# Summarise matched groups
groupdata <- data.frame(matrix(NA, ncol = 5, nrow = 4*2))
colnames(groupdata) <- c("Group", "Genotype", "N", "Score_A_mean", "Score_A_SD")
groupdata$Group <- rep(1:4, each = 2)
groupdata$Genotype <- 0:1
for (i in 1:nrow(groupdata)) {
  gpsubdata <- subdata1[subdata1$m.out4.subclass == groupdata$Group[i] & subdata1$genotype == groupdata$Genotype[i],]
  groupdata$N[i] <- length(unique(gpsubdata$ID))
  groupdata$Score_A_mean[i] <- mean(gpsubdata$QDiabetes_score_A)
  groupdata$Score_A_SD[i] <- sd(gpsubdata$QDiabetes_score_A)
}
write.table(groupdata, file = "matching_summary_scoreA.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)

# Calculate the mean and 95% CI of QDiabetes A and C scores per subclass per genotype
plotdata <- data.frame(matrix(NA, ncol = 6, nrow = 2*2*max(as.numeric(subclassdata$m.out4.subclass))))
colnames(plotdata) <- c("subclass", "genotype", "Qdiabetes_score", "mean", "lci", "uci")
plotdata$subclass <- rep(1:max(as.numeric(subclassdata$m.out4.subclass)), each = 2*2)
plotdata$genotype <- rep(0:1, each = 2)
plotdata$Qdiabetes_score <- c("A", "C")
for (i in 1:nrow(plotdata)) {
  subplotdata <- subdata1[subdata1$m.out4.subclass == plotdata$subclass[i] & subdata1$genotype == plotdata$genotype[i],]
  if (plotdata$Qdiabetes_score[i] == "A") {
    subplotdata$score <- subplotdata$QDiabetes_score_A
  } else {
    subplotdata$score <- subplotdata$QDiabetes_score_C
  }
  plotdata$mean[i] <- mean(subplotdata$score)
  plotdata$lci[i] <- mean(subplotdata$score) - (1.96*se(subplotdata$score))
  plotdata$uci[i] <- mean(subplotdata$score) + (1.96*se(subplotdata$score))
}
plotdata$genotype <- factor(plotdata$genotype, levels = 0:1, labels = c("No mutations", "Hemizygote"))
plotdata$subclass <- factor(plotdata$subclass, levels = 1:4, labels = c("Low risk", "Moderate risk", "High risk", "Very high risk"))

# Plot the range of QDiabetes A and C scores for the matched subclasses of individuals
ann_text <- data.frame(Qdiabetes_score = 1.5, mean = 70, lab = "Score C: Score A + HbA1c", subclass = "Low risk", genotype = factor("Hemizygote", levels = c("No mutations", "Hemizygote")))
png("qdiabetes_subclass_scoreA.png", 1200, 800)
ggplot(plotdata, aes(x = Qdiabetes_score, y = mean, group = factor(subclass), col = factor(subclass))) +
  geom_point(size = 5, position = position_dodge(0.5)) + facet_grid(. ~ genotype) +
  geom_line(position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0.3, position = position_dodge(0.5)) +
  ylab("10-year risk (%)") + xlab("QDiabetes-2018 risk score") +
  labs(col = "Matching group") + geom_label(data = ann_text, label = "Score C: Score A + HbA1c", col = "black", size = 7) +
  scale_y_continuous(breaks = seq(0, 100, by = 10), minor_breaks = seq(0, 100, 10)) + scale_color_manual(values = cbPalette[c(2:4,8)]) +
  theme_bw() + theme(text = element_text(size = 32),
                     panel.grid.minor = element_line(colour = "darkgrey", linewidth = 0.5), panel.grid.major = element_line(colour = "darkgrey", linewidth = 0.5))
dev.off()

table(subdata1$genotype, subdata1$m.out4.subclass)

## Net reclassification index (NRI)
nriresults <- data.frame(matrix(NA, nrow = 5*2, ncol = 16))
colnames(nriresults) <- c("Sex", "Ethnicity", "Genotype", "Label", "N", "N.case", "N.noncase", "NRI", "NRI.lci", "NRI.uci", "NRIe", "NRIe.lci", "NRIe.uci",
                          "NRIne", "NRIne.lci", "NRIne.uci")
nriresults$Sex <- rep(c(rep("Male", 2), rep("Female", 3)), each = 2)
nriresults$Ethnicity <- c(rep(c("Black", "Asian"), each = 2), rep(c("Black", "Asian"), each = 3))
nriresults$Genotype <- c(rep(0:1, 2), rep(0:2, 2))
nriresults$Label <- c(rep(c("No mutations", "Hemizygote"), 2), rep(c("No mutations", "Heterozygote", "Homozygote"), 2))

set.seed(24601)
for (i in 1:nrow(nriresults)) {
  nridata <- highdata[highdata$Sex == nriresults$Sex[i] & highdata$ethnic_group == nriresults$Ethnicity[i] & highdata$genotype == nriresults$Genotype[i],]
  
  nriresults$N[i] <- length(unique(nridata$ID))
  nriresults$N.case[i] <- length(unique(nridata[nridata$diabetes_strict_inc == 1 & nridata$t2d_anyage == 1,]$ID))
  nriresults$N.noncase[i] <- length(unique(nridata[nridata$t2d_anyage == 0,]$ID))
  
  nri_1 <- length(unique(nridata[nridata$high_risk_QDiabetes_A == 0 & nridata$high_risk_QDiabetes_C == 1 & nridata$diabetes_strict_inc == 1 & nridata$t2d_anyage == 1,]$ID))/
    length(unique(nridata[nridata$diabetes_strict_inc == 1 & nridata$t2d_anyage == 1,]$ID))
  nri_2 <- length(unique(nridata[nridata$high_risk_QDiabetes_A == 1 & nridata$high_risk_QDiabetes_C == 0 & nridata$diabetes_strict_inc == 1 & nridata$t2d_anyage == 1,]$ID))/
    length(unique(nridata[nridata$diabetes_strict_inc == 1 & nridata$t2d_anyage == 1,]$ID))
  
  nri_3 <- length(unique(nridata[nridata$high_risk_QDiabetes_A == 1 & nridata$high_risk_QDiabetes_C == 0 & nridata$t2d_anyage == 0,]$ID))/
    length(unique(nridata[nridata$t2d_anyage == 0,]$ID))
  nri_4 <- length(unique(nridata[nridata$high_risk_QDiabetes_A == 0 & nridata$high_risk_QDiabetes_C == 1 & nridata$t2d_anyage == 0,]$ID))/
    length(unique(nridata[nridata$t2d_anyage == 0,]$ID))
  
  nriresults$NRIe[i] <- nri_1 - nri_2
  nriresults$NRIne[i] <- nri_3 - nri_4
  nriresults$NRI[i] <- (nri_1 - nri_2) + (nri_3 - nri_4)
  
  # Bootstrap sample in order to generate confidence intervals
  if (!is.na(nriresults$NRI[i])) {
    bootresults <- data.frame(matrix(NA, nrow = 1000, ncol = 3))
    colnames(bootresults) <- c("NRI", "NRIe", "NRIne")
    for (j in 1:nrow(bootresults)) {
      while(is.na(bootresults$NRI[j])) {
        bootids <- sample(rownames(nridata), nrow(nridata), replace = TRUE)
        bootdata <- nridata[bootids,]
        
        nri_1 <- length(unique(bootdata[bootdata$high_risk_QDiabetes_A == 0 & bootdata$high_risk_QDiabetes_C == 1 & bootdata$diabetes_strict_inc == 1 & bootdata$t2d_anyage == 1,]$ID))/
          length(unique(bootdata[bootdata$diabetes_strict_inc == 1 & bootdata$t2d_anyage == 1,]$ID))
        nri_2 <- length(unique(bootdata[bootdata$high_risk_QDiabetes_A == 1 & bootdata$high_risk_QDiabetes_C == 0 & bootdata$diabetes_strict_inc == 1 & bootdata$t2d_anyage == 1,]$ID))/
          length(unique(bootdata[bootdata$diabetes_strict_inc == 1 & bootdata$t2d_anyage == 1,]$ID))
        
        nri_3 <- length(unique(bootdata[bootdata$high_risk_QDiabetes_A == 1 & bootdata$high_risk_QDiabetes_C == 0 & bootdata$t2d_anyage == 0,]$ID))/
          length(unique(bootdata[bootdata$t2d_anyage == 0,]$ID))
        nri_4 <- length(unique(bootdata[bootdata$high_risk_QDiabetes_A == 0 & bootdata$high_risk_QDiabetes_C == 1 & bootdata$t2d_anyage == 0,]$ID))/
          length(unique(bootdata[bootdata$t2d_anyage == 0,]$ID))
        
        bootresults$NRIe[j] <- nri_1 - nri_2
        bootresults$NRIne[j] <- nri_3 - nri_4
        bootresults$NRI[j] <- (nri_1 - nri_2) + (nri_3 - nri_4)
      }
    }
    nriresults$NRI.lci[i] <- nriresults$NRI[i] - (1.96*sd(bootresults$NRI))
    nriresults$NRI.uci[i] <- nriresults$NRI[i] + (1.96*sd(bootresults$NRI))
    nriresults$NRIe.lci[i] <- nriresults$NRIe[i] - (1.96*sd(bootresults$NRIe))
    nriresults$NRIe.uci[i] <- nriresults$NRIe[i] + (1.96*sd(bootresults$NRIe))
    nriresults$NRIne.lci[i] <- nriresults$NRIne[i] - (1.96*sd(bootresults$NRIne))
    nriresults$NRIne.uci[i] <- nriresults$NRIne[i] + (1.96*sd(bootresults$NRIne))
  }
}

nriresults1 <- nriresults
nriresults1$Case <- "All"
nriresults1 <- nriresults1[c("Sex", "Ethnicity", "Genotype", "Label", "Case", "NRI", "NRI.lci", "NRI.uci")]
nriresults2 <- nriresults
nriresults2$Case <- "Case"
nriresults2 <- nriresults2[c("Sex", "Ethnicity", "Genotype", "Label", "Case", "NRIe", "NRIe.lci", "NRIe.uci")]
nriresults3 <- nriresults
nriresults3$Case <- "Non-case"
nriresults3 <- nriresults3[c("Sex", "Ethnicity", "Genotype", "Label", "Case", "NRIne", "NRIne.lci", "NRIne.uci")]
colnames(nriresults1)[6:8] <- colnames(nriresults2)[6:8] <- colnames(nriresults3)[6:8] <- c("NRI", "LCI", "UCI")
nriresults <- rbind(nriresults1, nriresults2, nriresults3)

nriresults$Ethnicity <- factor(nriresults$Ethnicity, levels = c("Black", "Asian"))
nriresults$Label <- factor(nriresults$Label, levels = c("No mutations", "Heterozygote", "Homozygote", "Hemizygote"))
nriresults <- nriresults[nriresults$Label != "Homozygote",]
nriresults$NRI <- 100*nriresults$NRI
nriresults$LCI <- 100*nriresults$LCI
nriresults$UCI <- 100*nriresults$UCI

# Plot the NRI and 95% CI for all, cases and non-cases for each group
png("NRI_plot_male.png", 1300, 800)
ggplot(nriresults[nriresults$Sex == "Male",], aes(x = Label, y = NRI, group = Case, col = Case)) +
  geom_point(size = 6, position = position_dodge(0.5)) + facet_grid(. ~ Ethnicity) +
  geom_errorbar(aes(ymin = LCI, ymax = UCI), width = 0.3, position = position_dodge(0.5), linewidth = 1.5) +
  geom_hline(yintercept = 0, col = "black") + ylab("Net reclassification index (%)") + xlab("") + labs(col = "") +
  ggtitle("Net reclassification index of score C vs score A") +
  scale_color_manual(values = cbPalette[2:4]) + theme_bw() + theme(text = element_text(size = 32))
dev.off()

png("NRI_plot_female.png", 1300, 800)
ggplot(nriresults[nriresults$Sex == "Female",], aes(x = Label, y = NRI, group = Case, col = Case)) +
  geom_point(size = 6, position = position_dodge(0.5)) + facet_grid(. ~ Ethnicity) +
  geom_errorbar(aes(ymin = LCI, ymax = UCI), width = 0.3, position = position_dodge(0.5), linewidth = 1.5) +
  geom_hline(yintercept = 0, col = "black") + ylab("Net reclassification index (%)") + xlab("") + labs(col = "") +
  ggtitle("Net reclassification index of score C vs score A") +
  scale_color_manual(values = cbPalette[2:4]) + theme_bw() + theme(text = element_text(size = 32))
dev.off()

# Extract sample sizes
table(nriresults[nriresults$Sex == "Female",]$Label)

## Check for BMI~age relationship when comparing QDiabetes variables across genotypes
bmi_geno <- lm(BMI ~ genotype, data = subdata1)
summary(bmi_geno)

bmi_age_geno <- lm(BMI ~ age + genotype, data = subdata1)
summary(bmi_age_geno)

## Find the number + percentage of T2D diagnsoses after 2009 at 40-74 years (having NHS Health Check)
nhs_check_data <- subdata[subdata$diabetes_strict_inc == 1 & subdata$t2d_anyage == 1 & !is.na(subdata$t2d_date_GP_self_min) & subdata$t2d_date_GP_self_min >= as.Date("2009-1-1") &
                            !is.na(subdata$t2d_age_GP_self_min) & subdata$t2d_age_GP_self_min >= 40 & subdata$t2d_age_GP_self_min <= 74,]
length(unique(nhs_check_data$ID))
length(unique(nhs_check_data$ID))/length(unique(subdata[subdata$diabetes_strict_inc == 1 & subdata$t2d_anyage == 1,]$ID))*100

## Summarize clinical characteristics of carriers and non-carriers

# Keep only individuals who are diagnoseed with T2D after baseline visit
t2d_inc_data <- subdata[subdata$diabetes_strict_inc == 1 & subdata$t2d_anyage == 1,]

## Calculate QDiabetes score C
t2d_inc_data$QDiabetes_score_C <- QDR2018C(sex = t2d_inc_data$Sex, age = t2d_inc_data$age, bmi = t2d_inc_data$BMI, ethn = t2d_inc_data$ethnic_QDiabetes, smoke = t2d_inc_data$smoke_status, tds = t2d_inc_data$TDI,
                                           fhdm = t2d_inc_data$fam_hist_diab, htn = t2d_inc_data$high_blood_pres, cvd = t2d_inc_data$CVD, gdm = t2d_inc_data$gest_diabetes, pcos = t2d_inc_data$PCOS,
                                           learn = t2d_inc_data$learn_disability, psy = t2d_inc_data$schiz_bipolar, ster = t2d_inc_data$steroid, stat = t2d_inc_data$statin, apsy = t2d_inc_data$antipsychotic,
                                           hba1c = t2d_inc_data$HbA1c)

# Identify individuals at high 10-year risk using QDiabetes score C
t2d_inc_data$high_risk_QDiabetes_C <- 0
t2d_inc_data[t2d_inc_data$QDiabetes_score_C >= risk_threshold_C,]$high_risk_QDiabetes_C <- 1

# Subset the dataframe to only Black and Asian ethnic groups with their respective genotypes labelled
t2d_inc_data <- t2d_inc_data[t2d_inc_data$ethnic_group %in% c("Black", "Asian"),]
t2d_inc_data$ethnic_group <- factor(t2d_inc_data$ethnic_group, levels = c("Black", "Asian"))
t2d_inc_data$genotype <- NA
t2d_inc_data[t2d_inc_data$ethnic_group == "Black",]$genotype <- t2d_inc_data[t2d_inc_data$ethnic_group == "Black",]$`23:154536002:C:T`
t2d_inc_data[t2d_inc_data$ethnic_group == "Asian",]$genotype <- t2d_inc_data[t2d_inc_data$ethnic_group == "Asian",]$`23:154534419:G:A`
t2d_inc_data <- t2d_inc_data[!is.na(t2d_inc_data$genotype),]

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
t2d_inc_data[t2d_inc_data$Sex == "Male" & t2d_inc_data$genotype == 2,]$genotype <- 1

# Fill empty dataframe with summary characteristics of each risk variable for each sub-cohort
tabdata <- data.frame(matrix(NA, nrow = 10, ncol = 4+(31*2)))
colnames(tabdata) <- c("Sex", "Ethnicity", "Genotype", "N", "Age.Mean", "Age.SD", "BMI.Mean", "BMI.SD",
                       "Ethnic.African.N", "Ethnic.African.Percent", "Ethnic.Caribbean.N", "Ethnic.Caribbean.Percent",
                       "Ethnic.Bangladeshi.N", "Ethnic.Bangladeshi.Percent", "Ethnic.Pakistani.N", "Ethnic.Pakistani.Percent",
                       "Ethnic.Indian.N", "Ethnic.Indian.Percent", "Ethnic.Chinese.N", "Ethnic.Chinese.Percent",
                       "Ethnic.OtherAsian.N", "Ethnic.OtherAsian.Percent", "Ethnic.Other.N", "Ethnic.Other.Percent",
                       "Smoke.Non.N", "Smoke.Non.Percent", "Smoke.Ex.N", "Smoke.Ex.Percent", "Smoke.Light.N", "Smoke.Light.Percent",
                       "Smoke.Mod.N", "Smoke.Mod.Percent", "Smoke.Heavy.N", "Smoke.Heavy.Percent",
                       "TDI.Mean", "TDI.SD", "Fam.Hist.Diab.N", "Fam.Hist.Diab.Percent",
                       "Hypert.N", "Hypert.Percent", "CVD.N", "CVD.Percent", "Gest.Diab.N", "Gest.Diab.Percent", "PCOS.N", "PCOS.Percent",
                       "Learn.Dis.N", "Learn.Dis.Percent", "Schiz.Bipolar.N", "Schiz.Bipolar.Percent", "Steroid.N", "Steroid.Percent",
                       "Statin.N", "Statin.Percent", "Antipsy.N", "Antipsy.Percent", "HbA1c.Mean", "HbA1c.SD", "QDiab.A.Mean", "QDiab.A.SD",
                       "High.Risk.A.N", "High.Risk.A.Percent", "QDiab.C.Mean", "QDiab.C.SD", "High.Risk.C.N", "High.Risk.C.Percent")
tabdata$Sex <- c(rep("Male", 4), rep("Female", 6))
tabdata$Ethnicity <- c(rep(c("Black", "Asian"), each = 2), rep(c("Black", "Asian"), each = 3))
tabdata$Genotype <- c(rep(0:1, 2), rep(0:2, 2))

for (i in 1:nrow(tabdata)) {
  subdata1 <- t2d_inc_data[t2d_inc_data$Sex == tabdata$Sex[i] & t2d_inc_data$ethnic_group == tabdata$Ethnicity[i] & t2d_inc_data$genotype == tabdata$Genotype[i],]
  tabdata$N[i] <- length(unique(subdata1$ID))
  tabdata$Age.Mean[i] <- mean(subdata1$age)
  tabdata$Age.SD[i] <- sd(subdata1$age)
  tabdata$BMI.Mean[i] <- mean(subdata1$BMI)
  tabdata$BMI.SD[i] <- sd(subdata1$BMI)
  
  tabdata$Ethnic.African.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "BlackAfrican",]$ID))
  tabdata$Ethnic.African.Percent[i] <- tabdata$Ethnic.African.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Caribbean.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "BlackCaribbean",]$ID))
  tabdata$Ethnic.Caribbean.Percent[i] <- tabdata$Ethnic.Caribbean.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Bangladeshi.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "Bangladeshi",]$ID))
  tabdata$Ethnic.Bangladeshi.Percent[i] <- tabdata$Ethnic.Bangladeshi.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Pakistani.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "Pakistani",]$ID))
  tabdata$Ethnic.Pakistani.Percent[i] <- tabdata$Ethnic.Pakistani.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Indian.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "Indian",]$ID))
  tabdata$Ethnic.Indian.Percent[i] <- tabdata$Ethnic.Indian.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Chinese.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "Chinese",]$ID))
  tabdata$Ethnic.Chinese.Percent[i] <- tabdata$Ethnic.Chinese.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.OtherAsian.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "OtherAsian",]$ID))
  tabdata$Ethnic.OtherAsian.Percent[i] <- tabdata$Ethnic.OtherAsian.N[i]/tabdata$N[i]*100
  tabdata$Ethnic.Other.N[i] <- length(unique(subdata1[subdata1$ethnic_QDiabetes == "Other",]$ID))
  tabdata$Ethnic.Other.Percent[i] <- tabdata$Ethnic.Other.N[i]/tabdata$N[i]*100
  
  tabdata$Smoke.Non.N[i] <- length(unique(subdata1[subdata1$smoke_status == "Non",]$ID))
  tabdata$Smoke.Non.Percent[i] <- tabdata$Smoke.Non.N[i]/tabdata$N[i]*100
  tabdata$Smoke.Ex.N[i] <- length(unique(subdata1[subdata1$smoke_status == "Ex",]$ID))
  tabdata$Smoke.Ex.Percent[i] <- tabdata$Smoke.Ex.N[i]/tabdata$N[i]*100
  tabdata$Smoke.Light.N[i] <- length(unique(subdata1[subdata1$smoke_status == "Light",]$ID))
  tabdata$Smoke.Light.Percent[i] <- tabdata$Smoke.Light.N[i]/tabdata$N[i]*100
  tabdata$Smoke.Mod.N[i] <- length(unique(subdata1[subdata1$smoke_status == "Moderate",]$ID))
  tabdata$Smoke.Mod.Percent[i] <- tabdata$Smoke.Mod.N[i]/tabdata$N[i]*100
  tabdata$Smoke.Heavy.N[i] <- length(unique(subdata1[subdata1$smoke_status == "Heavy",]$ID))
  tabdata$Smoke.Heavy.Percent[i] <- tabdata$Smoke.Heavy.N[i]/tabdata$N[i]*100
  
  tabdata$TDI.Mean[i] <- mean(subdata1$TDI)
  tabdata$TDI.SD[i] <- sd(subdata1$TDI)
  
  tabdata$Fam.Hist.Diab.N[i] <- length(unique(subdata1[subdata1$fam_hist_diab == 1,]$ID))
  tabdata$Fam.Hist.Diab.Percent[i] <- tabdata$Fam.Hist.Diab.N[i]/tabdata$N[i]*100
  
  tabdata$Hypert.N[i] <- length(unique(subdata1[subdata1$high_blood_pres == 1,]$ID))
  tabdata$Hypert.Percent[i] <- tabdata$Hypert.N[i]/tabdata$N[i]*100
  
  tabdata$CVD.N[i] <- length(unique(subdata1[subdata1$CVD == 1,]$ID))
  tabdata$CVD.Percent[i] <- tabdata$CVD.N[i]/tabdata$N[i]*100
  
  if (tabdata$Sex[i] == "Female") {
    tabdata$Gest.Diab.N[i] <- length(unique(subdata1[subdata1$gest_diabetes == 1,]$ID))
    tabdata$Gest.Diab.Percent[i] <- tabdata$Gest.Diab.N[i]/tabdata$N[i]*100
    
    tabdata$PCOS.N[i] <- length(unique(subdata1[subdata1$PCOS == 1,]$ID))
    tabdata$PCOS.Percent[i] <- tabdata$PCOS.N[i]/tabdata$N[i]*100
  }
  
  tabdata$Learn.Dis.N[i] <- length(unique(subdata1[subdata1$learn_disability == 1,]$ID))
  tabdata$Learn.Dis.Percent[i] <- tabdata$Learn.Dis.N[i]/tabdata$N[i]*100
  
  tabdata$Schiz.Bipolar.N[i] <- length(unique(subdata1[subdata1$schiz_bipolar == 1,]$ID))
  tabdata$Schiz.Bipolar.Percent[i] <- tabdata$Schiz.Bipolar.N[i]/tabdata$N[i]*100
  
  tabdata$Steroid.N[i] <- length(unique(subdata1[subdata1$steroid == 1,]$ID))
  tabdata$Steroid.Percent[i] <- tabdata$Steroid.N[i]/tabdata$N[i]*100
  
  tabdata$Statin.N[i] <- length(unique(subdata1[subdata1$statin == 1,]$ID))
  tabdata$Statin.Percent[i] <- tabdata$Statin.N[i]/tabdata$N[i]*100
  
  tabdata$Antipsy.N[i] <- length(unique(subdata1[subdata1$antipsychotic == 1,]$ID))
  tabdata$Antipsy.Percent[i] <- tabdata$Antipsy.N[i]/tabdata$N[i]*100
  
  tabdata$HbA1c.Mean[i] <- mean(subdata1$HbA1c)
  tabdata$HbA1c.SD[i] <- sd(subdata1$HbA1c)
  
  tabdata$QDiab.A.Mean[i] <- mean(subdata1$QDiabetes_score_A)
  tabdata$QDiab.A.SD[i] <- sd(subdata1$QDiabetes_score_A)
  
  tabdata$High.Risk.A.N[i] <- length(unique(subdata1[subdata1$high_risk_QDiabetes_A == 1,]$ID))
  tabdata$High.Risk.A.Percent[i] <- tabdata$High.Risk.A.N[i]/tabdata$N[i]*100
  
  tabdata$QDiab.C.Mean[i] <- mean(subdata1$QDiabetes_score_C)
  tabdata$QDiab.C.SD[i] <- sd(subdata1$QDiabetes_score_C)
  
  tabdata$High.Risk.C.N[i] <- length(unique(subdata1[subdata1$high_risk_QDiabetes_C == 1,]$ID))
  tabdata$High.Risk.C.Percent[i] <- tabdata$High.Risk.C.N[i]/tabdata$N[i]*100
}

write.table(tabdata, file = "QDiabetes_vars_summary.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)

## Complications analysis ##

# Check how many lost from T2D definition due to 35-year-old age restriction
nrow(alldata[alldata$t2d_over35 == 1,])
nrow(alldata[alldata$t2d_anyage == 1,])

# Make dataframe of those with T2D only (diagnosed at any time)
alldata <- alldata[alldata$t2d_anyage == 1,]

# Meta-analyse both variants (+ corresponding ethnicities) for increased power since they have similar effect on HbA1c
alldata <- alldata[alldata$ethnic_group %in% c("Black", "Asian"),]
alldata$genotype <- NA
alldata[alldata$ethnic_group == "Black",]$genotype <- alldata[alldata$ethnic_group == "Black",]$`23:154536002:C:T`
alldata[alldata$ethnic_group == "Asian",]$genotype <- alldata[alldata$ethnic_group == "Asian",]$`23:154534419:G:A`
alldata <- alldata[!is.na(alldata$genotype),]

# Recode the male homozygote genotypes from 2 to 1 for ease of the regression models - to keep as continuous variable (makes no difference)
alldata[alldata$Sex == "Male" & alldata$genotype == 2,]$genotype <- 1

# Generate variable for source of complication record - for all complications other than CV death (as these only from death records)
alldata$ret_source <- NA
alldata[alldata$ret_HES == 1 & alldata$ret_self == 0,]$ret_source <- "HES"
alldata[alldata$ret_HES == 0 & alldata$ret_self == 1,]$ret_source <- "self"
alldata[alldata$ret_HES == 1 & alldata$ret_self == 1,]$ret_source <- "Both"

alldata$DKD_source <- NA
alldata[alldata$DKD_HES == 1 & alldata$DKD_self == 0,]$DKD_source <- "HES"
alldata[alldata$DKD_HES == 0 & alldata$DKD_self == 1,]$DKD_source <- "self"
alldata[alldata$DKD_HES == 1 & alldata$DKD_self == 1,]$DKD_source <- "Both"

alldata$neur_source <- NA
alldata[alldata$neur_HES == 1 & alldata$neur_self == 0,]$neur_source <- "HES"
alldata[alldata$neur_HES == 0 & alldata$neur_self == 1,]$neur_source <- "self"
alldata[alldata$neur_HES == 1 & alldata$neur_self == 1,]$neur_source <- "Both"

alldata$micro_source <- NA
alldata[alldata$micro_HES == 1 & alldata$micro_self == 0,]$micro_source <- "HES"
alldata[alldata$micro_HES == 0 & alldata$micro_self == 1,]$micro_source <- "self"
alldata[alldata$micro_HES == 1 & alldata$micro_self == 1,]$micro_source <- "Both"

alldata$MI_source <- NA
alldata[alldata$MI_HES == 1 & alldata$MI_self == 0,]$MI_source <- "HES"
alldata[alldata$MI_HES == 0 & alldata$MI_self == 1,]$MI_source <- "self"
alldata[alldata$MI_HES == 1 & alldata$MI_self == 1,]$MI_source <- "Both"

alldata$stroke_source <- NA
alldata[alldata$stroke_HES == 1 & alldata$stroke_self == 0,]$stroke_source <- "HES"
alldata[alldata$stroke_HES == 0 & alldata$stroke_self == 1,]$stroke_source <- "self"
alldata[alldata$stroke_HES == 1 & alldata$stroke_self == 1,]$stroke_source <- "Both"

alldata$macro_source <- NA
alldata[alldata$macro_HES == 1 & alldata$macro_self == 0,]$macro_source <- "HES"
alldata[alldata$macro_HES == 0 & alldata$macro_self == 1,]$macro_source <- "self"
alldata[alldata$macro_HES == 1 & alldata$macro_self == 1,]$macro_source <- "Both"

alldata$comps_source <- NA
alldata[alldata$comps_HES == 1 & alldata$comps_self == 0,]$comps_source <- "HES"
alldata[alldata$comps_HES == 0 & alldata$comps_self == 1,]$comps_source <- "self"
alldata[alldata$comps_HES == 1 & alldata$comps_self == 1,]$comps_source <- "Both"

length(unique(alldata$ID))

# Tabulate genotype against source of complication record (HES, self-reported or both) for each complication/ethnicity
testdata <- data.frame(matrix(NA, nrow = 2*2*8, ncol = 5))
colnames(testdata) <- c("Sex", "Ethnicity", "Complication", "Test", "P")
testdata$Sex <- rep(c("Male", "Female"), each = 2*8)
testdata$Ethnicity <- rep(c("Black", "Asian"), each = 8)
testdata$Complication <- c("ret", "dkd", "neur", "micro", "mi", "stroke", "macro", "comps")
for (i in 1:nrow(testdata)) {
  sourcevar <- paste0(testdata$Complication[i], "_source")
  x <- table(alldata[alldata$Sex == testdata$Sex[i] & alldata$ethnic_group == testdata$Ethnicity[i],]$genotype, alldata[alldata$Sex == testdata$Sex[i] & alldata$ethnic_group == testdata$Ethnicity[i], colnames(alldata) == sourcevar])
  print(x)
  if (ncol(x) > 1) {
    if (all(x > 5)) {
      testdata$Test[i] <- "Chisq"
      testdata$P[i] <- chisq.test(x)$p.value
    } else {
      testdata$Test[i] <- "Fisher"
      testdata$P[i] <- fisher.test(x)$p.value
    }
  }
}

# Read in the Genes & Health model output for south Asians
system("dx download /#####/GnH_comps_table.csv")
ghdata <- read.csv("GnH_comps_table.csv", header = TRUE, stringsAsFactors = FALSE)

# Rename the Genes & Health complication names to match those in UKB data
colnames(ghdata)[colnames(ghdata) %in% c("Ethnicity", "Genotype")] <- tolower(colnames(ghdata)[colnames(ghdata) %in% c("Ethnicity", "Genotype")])

### Compare occurrence of diabetes complications - use larger comprehensive code list definitions for MI and stroke outcomes ###

# Tabulate the occurrence of diabetes complications for each group and compare genotypes for each variant - by sex
tabdata <- data.frame(matrix(NA, nrow = 9*(16+6), ncol = 13))
colnames(tabdata) <- c("Complication", "Study", "Ethnicity", "Sex", "N.0", "N.1", "N.2", "Ncomp.0", "Ncomp.1", "Ncomp.2", "logOR", "Var", "SE")
tabdata$Complication <- rep(c("Ret", "DKD", "Neur", "Micro", "CV_death", "MI", "Stroke", "Macro", "Comps"), each = (16+6))
tabdata$Study <- c(rep("UKB", 16), rep("G&H", 6))
tabdata$Ethnicity <- rep(c("Black", "Asian", "African", "Caribbean", "Other black", "East Asian", "South Asian", "Other Asian", "South Asian", "Bangladeshi", "Pakistani"), each = 2)
tabdata$Sex <- c("Male", "Female")
tabdata$r2 <- NA

for (i in 1:nrow(tabdata)) {
  if (tabdata$Study[i] == "UKB") {
    if (tabdata$Ethnicity[i] %in% c("Black", "Asian")) {
      subdata <- alldata[alldata$ethnic_group == tabdata$Ethnicity[i],]
    } else {
      subdata <- alldata[alldata$sub_ethnic_group == tabdata$Ethnicity[i],]
    }
  } else if (tabdata$Study[i] == "G&H") {
    subdata <- ghdata
    if (tabdata$Ethnicity[i] != "South Asian") {
      subdata <- subdata[subdata$ethnicity == tabdata$Ethnicity[i],]
    }
  }
  subdata <- subdata[subdata$Sex == tabdata$Sex[i],]
  outcome <- tabdata$Complication[i]
  
  if (tabdata$Study[i] == "UKB") {
    if (!(outcome %in% c("DKD", "MI", "CV_death"))) {
      outcome <- tolower(outcome)
    }
    if (outcome != "CV_death") {
      outcome <- paste0(outcome, "_HES_self")
    }
  } else if (tabdata$Study[i] == "G&H") {
    subdata$no_comp <- unlist(c(subdata$Total - subdata[outcome]))
    colnames(subdata)[colnames(subdata) == outcome] <- "my_comp"
    comppos <- uncount(subdata, my_comp)
    comppos[paste(outcome)] <- 1
    compneg <- uncount(subdata, no_comp)
    compneg[paste(outcome)] <- 0
    subdata <- rbind(comppos[c("ethnicity", "genotype", outcome)], compneg[c("ethnicity", "genotype", outcome)])
  }
  if (tabdata$Sex[i] == "Male") {
    x <- table(factor(subdata$genotype, levels = 0:1), factor(unlist(c(subdata[outcome])), levels = 0:1))
    if (((tabdata$Study[i] == "UKB" & tabdata$Ethnicity[i] %in% c("Black", "Asian")) | (tabdata$Study[i] == "G&H" & tabdata$Ethnicity[i] == "South Asian")) & length(unique(subdata$genotype)) > 1) {
      z <- glm(paste0(outcome, " ~ genotype + ethnicity"), data = subdata, family = binomial(link = "logit"))
      tabdata$logOR[i] <- summary(z)$coefficients["genotype", "Estimate"]
      tabdata$SE[i] <- summary(z)$coefficients["genotype", "Std. Error"]
    } else {
      dat1 <- escalc(measure = "OR", ai = x[2,2], bi = x[2,1], ci = x[1,2], di = x[1,1])
      tabdata$logOR[i] <- dat1$yi
      tabdata$Var[i] <- dat1$vi
    }
  } else if (length(unique(subdata$genotype)) > 1) {
    x <- table(factor(subdata$genotype, levels = 0:2), factor(unlist(c(subdata[outcome])), levels = 0:1))
    if ((tabdata$Study[i] == "UKB" & tabdata$Ethnicity[i] %in% c("Black", "Asian")) | (tabdata$Study[i] == "G&H" & tabdata$Ethnicity[i] == "South Asian")) {
      z <- glm(paste0(outcome, " ~ genotype + ethnicity"), data = subdata, family = binomial(link = "logit"))
    } else {
      z <- glm(paste0(outcome, " ~ genotype"), data = subdata, family = binomial(link = "logit"))
    }
    tabdata$logOR[i] <- summary(z)$coefficients["genotype", "Estimate"]
    tabdata$SE[i] <- summary(z)$coefficients["genotype", "Std. Error"]
  }
  # If model has been poorly fitted (with sparse data that we can't fully predict atm) - then re-fit using penalised regression model
  if (!is.na(tabdata$SE[i])) {
    tabdata$r2[i] <- 1 - (summary(z)$deviance/summary(z)$null.deviance)
  }
  
  tabdata$N.0[i] <- nrow(subdata[subdata$genotype == 0,])
  tabdata$Ncomp.0[i] <- nrow(subdata[subdata$genotype == 0 & subdata[colnames(subdata) == outcome] == 1,])
  tabdata$N.1[i] <- nrow(subdata[subdata$genotype == 1,])
  tabdata$Ncomp.1[i] <- nrow(subdata[subdata$genotype == 1 & subdata[colnames(subdata) == outcome] == 1,])
  if (tabdata$Sex[i] == "Female") {
    tabdata$N.2[i] <- nrow(subdata[subdata$genotype == 2,])
    tabdata$Ncomp.2[i] <- nrow(subdata[subdata$genotype == 2 & subdata[colnames(subdata) == outcome] == 1,])
  }
}

if (!is.na(tabdata$SE[i]) & tabdata$SE[i] > 1000 & length(unique(subdata$genotype)) > 1) {
  #if (r2 < 0.2)
  if ((tabdata$Study[i] == "UKB" & tabdata$Ethnicity[i] %in% c("Black", "Asian")) | (tabdata$Study[i] == "G&H" & tabdata$Ethnicity[i] == "South Asian")) {
    z <- logistf(paste0(outcome, " ~ genotype + ethnicity"), data = subdata)
  } else {
    z <- logistf(paste0(outcome, " ~ genotype"), data = subdata)
  }
  tabdata$logOR[i] <- z$coefficients["genotype"]
  tabdata$SE[i] <- sqrt(diag(vcov(z)))["genotype"]
}

write.table(tabdata, file = "comps_OR_model_output.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload comps_OR_model_output.txt")

# Generate model diagnostic plots for the regression models

z <- glm(micro_HES_self ~ genotype + ethnicity, data = alldata, family = binomial(link = "logit"))
alldata |> 
  mutate(comp_res = coef(z)["genotype"]*genotype + residuals(mod, type = "working")) |> 
  ggplot(aes(x = genotype, y = comp_res)) +
  geom_point() +
  geom_smooth(color = "red", method = "lm", linetype = 2, se = F) +
  geom_smooth(se = F)

### SOLUTION TO SPARSE DATA POOR MODEL FIT (1) - DROP POORLY FITTING MODELS FROM META-ANALYSIS + PLOTS

metadata <- tabdata
metadata[metadata$Sex == "Male" & metadata$Ethnicity == "Asian" & metadata$Complication == "DKD",]$logOR <- NA
metadata[metadata$Sex == "Male" & metadata$Ethnicity == "Asian" & metadata$Complication == "DKD",]$SE <- NA
metadata[metadata$Sex == "Female" & metadata$Ethnicity == "Asian" & metadata$Complication == "Neur",]$logOR <- NA
metadata[metadata$Sex == "Female" & metadata$Ethnicity == "Asian" & metadata$Complication == "Neur",]$SE <- NA
metadata[metadata$Sex == "Male" & metadata$Ethnicity == "Asian" & metadata$Complication == "CV_death",]$logOR <- NA
metadata[metadata$Sex == "Male" & metadata$Ethnicity == "Asian" & metadata$Complication == "CV_death",]$SE <- NA

### Conduct meta-analysis of the different ethnic groups/variants and studies ###

# Meta-analyse the model output (odds of developing complication per additional allele (females) / carriers vs non-carriers (males))
myresults <- data.frame(matrix(NA, nrow = 9*2, ncol = 10))
colnames(myresults) <- c("Complication", "Sex", "Beta", "SE", "P", "Q", "I2", "hetP", "df", "tau2")
myresults$Complication <- rep(c("Ret", "DKD", "Neur", "Micro", "CV_death", "MI", "Stroke", "Macro", "Comps"), each = 2)
myresults$Sex <- c("Male", "Female")
mlist <- flist <- list()

for (i in 1:nrow(myresults)) {
  subdata <- metadata[metadata$Sex == myresults$Sex[i] & ((metadata$Study == "UKB" & metadata$Ethnicity %in% c("Black", "Asian")) | (metadata$Study == "G&H" & metadata$Ethnicity == "South Asian")) &
                        metadata$Complication == myresults$Complication[i] & !is.na(metadata$logOR),]
  meta <- rma(yi = logOR, sei = SE, data = subdata, method = "REML")
  myresults$Beta[i] <- meta$beta[,1]
  myresults$SE[i] <- meta$se
  myresults$P[i] <- meta$pval
  myresults$Q[i] <- meta$QE
  myresults$I2[i] <- meta$I2
  myresults$hetP[i] <- meta$QEp
  myresults$df[i] <- meta$k - 1
  myresults$tau2[i] <- meta$tau2
  if (myresults$Sex[i] == "Male") {
    mlist <- append(mlist, list(meta))
  } else {
    flist <- append(flist, list(meta))
  }
}

names(mlist) <- names(flist) <- c("Ret", "DKD", "Neur", "Micro", "CV_death", "MI", "Stroke", "Macro", "Comps")

write.table(myresults, file = "meta_comps.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload meta_comps.txt")

# Generate forest plots portraying the odds of developing each complication for micro/macrovascular and each sex

tabdata$label <- paste0(tabdata$Study, " ", tabdata$Ethnicity)

tabdata$N.0 <- prettyNum(tabdata$N.0, big.mark = ",", scientific = FALSE)
tabdata[tabdata$N.1 < 5 & tabdata$N.1 != 0,]$N.1 <- "<5"
tabdata[!is.na(tabdata$N.2) & tabdata$N.2 < 5 & tabdata$N.2 != 0,]$N.2 <- "<5"

tabdata$Ncomp.0 <- prettyNum(tabdata$Ncomp.0, big.mark = ",", scientific = FALSE)
tabdata[tabdata$Ncomp.1 < 5 & tabdata$Ncomp.1 != 0,]$Ncomp.1 <- "<5"
tabdata[!is.na(tabdata$Ncomp.2) & tabdata$Ncomp.2 < 5 & tabdata$Ncomp.2 != 0,]$Ncomp.2 <- "<5"


## OPTION - Completely remove dropped studies (including N) from forest plots

plotdata <- tabdata[tabdata$Sex == "Male" & ((tabdata$Study == "UKB" & tabdata$Ethnicity %in% c("Black", "Asian")) | (tabdata$Study == "G&H" & tabdata$Ethnicity == "South Asian")) &
                      tabdata$Complication %in% c("Ret", "DKD", "Neur", "Micro"),]
plotdata$col <- cbPalette[c(6:7,4)]
plotdata <- plotdata[!(plotdata$Sex == "Male" & plotdata$Ethnicity == "Asian" & plotdata$Complication == "DKD"),]
width <- 1800*reso/72
height <- 1100*reso/72
png("forestplot_meta_micro_comps_male.png", width, height, res = reso)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$logOR, sei = plotdata$SE, slab = plotdata$label,
                   xlab = "Odds of developing complication (log scale)", xlim = c(-7.5, 4.5), ylim = c(-0.5, 31), cex = 2, col = plotdata$col,
                   atransf = exp, at = log(c(0.05, 0.25, 1, 5, 15)), rows = c(27:25, 19:18, 12:10, 4:2), header = c("Complication/Ethnicity", "Odds Ratio [95% CI]"),
                   alim = log(c(0.05, 16)))
text(-7.5, c(28, 20, 13, 5), pos = 4, c("Retinopathy", "Nephropathy", "Neuropathy", "Microvascular"), font = 4, cex = 2)
text(mean(c(-4.65, -3.4)), 31, "No of events / Total", cex = 2, font = 2)
text(c(-4.65, -3.4), c(30, 29.9), c("No mutations", "Hemizygote"), cex = 2, font = 2)
segments(-4.65-0.6, 30.5, -3.4+0.6, 30.5)
text(-4.65, rev(metaplot$rows), paste0(plotdata$Ncomp.0, " / ", plotdata$N.0), col = plotdata$col, cex = 2)
text(-3.4, rev(metaplot$rows), paste0(plotdata$Ncomp.1, " / ", plotdata$N.1), col = plotdata$col, cex = 2)
addpoly(mlist$Ret, row = 23, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$DKD, row = 16, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$Neur, row = 8, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$Micro, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(-7.5, 23, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$Ret$I2, digits = 1)), "%, ", p[heterogeneity],
                                              .(fmtp(mlist$Ret$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 16, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$DKD$I2, digits = 1)), "%, ", p[heterogeneity],
                                              .(fmtp(mlist$DKD$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 8, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$Neur$I2, digits = 1)), "%, ", p[heterogeneity],
                                             .(fmtp(mlist$Neur$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 0, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$Micro$I2, digits = 1)), "%, ", p[heterogeneity],
                                             .(fmtp(mlist$Micro$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
dev.off()

plotdata <- tabdata[tabdata$Sex == "Female" & ((tabdata$Study == "UKB" & tabdata$Ethnicity %in% c("Black", "Asian")) | (tabdata$Study == "G&H" & tabdata$Ethnicity == "South Asian")) &
                      tabdata$Complication %in% c("Ret", "DKD", "Neur", "Micro"),]
plotdata$col <- cbPalette[c(6:7,4)]
plotdata <- plotdata[!(plotdata$Sex == "Female" & plotdata$Ethnicity == "Asian" & plotdata$Complication == "Neur"),]
png("forestplot_meta_micro_comps_female.png", 1900, 1100)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$logOR, sei = plotdata$SE, slab = plotdata$label,
                   xlab = "Odds of developing complication (log scale)", xlim = c(-7, 4.5), ylim = c(-0.5, 31), cex = 2, col = plotdata$col,
                   atransf = exp, at = log(c(0.25, 0.5, 1, 5, 15)), rows = c(27:25, 19:17, 11:10, 4:2), header = c("Complication/Ethnicity", "Odds Ratio [95% CI]"))
text(-7, c(28, 20, 12, 5), pos = 4, c("Retinopathy", "Nephropathy", "Neuropathy", "Microvascular"), font = 4, cex = 2)
text(-3.2, 31, "No of events / Total", cex = 2, font = 2)
text(c(-4.4, -3.2, -2), c(30, 29.9, 29.9), c("No mutations", "Heterozygote", "Homozygote"), cex = 2, font = 2)
segments(-4.4-0.5, 30.5, -2+0.5, 30.5)
text(-4.4, rev(metaplot$rows), paste0(plotdata$Ncomp.0, " / ", plotdata$N.0), col = plotdata$col, cex = 2)
text(-3.2, rev(metaplot$rows), paste0(plotdata$Ncomp.1, " / ", plotdata$N.1), col = plotdata$col, cex = 2)
text(-2, rev(metaplot$rows), paste0(plotdata$Ncomp.2, " / ", plotdata$N.2), col = plotdata$col, cex = 2)
addpoly(flist$Ret, row = 23, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$DKD, row = 15, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$Neur, row = 8, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$Micro, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(-7, 23, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$Ret$I2, digits = 1)), "%, ", p[heterogeneity],
                                            .(fmtp(flist$Ret$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 15, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$DKD$I2, digits = 1)), "%, ", p[heterogeneity],
                                            .(fmtp(flist$DKD$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 8, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$Neur$I2, digits = 1)), "%, ", p[heterogeneity],
                                           .(fmtp(flist$Neur$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 0, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$Micro$I2, digits = 1)), "%, ", p[heterogeneity],
                                           .(fmtp(flist$Micro$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
dev.off()

plotdata <- tabdata[(tabdata$Sex == "Male" & ((tabdata$Study == "UKB" & tabdata$Ethnicity %in% c("Black", "Asian")) | (tabdata$Study == "G&H" & tabdata$Ethnicity == "South Asian")) &
                       tabdata$Complication %in% c("CV_death", "MI", "Stroke", "Macro")),]
plotdata$col <- cbPalette[c(6:7,4)]
plotdata <- plotdata[!(plotdata$Ethnicity == "Asian" & plotdata$Complication == "CV_death"),]
width <- 1800*reso/72
height <- 1100*reso/72
png("forestplot_meta_macro_comps_male.png", width, height, res = reso)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$logOR, sei = plotdata$SE, slab = plotdata$label,
                   xlab = "Odds of developing complication (log scale)", xlim = c(-7.5, 4.5), ylim = c(-0.5, 31), cex = 2, col = plotdata$col,
                   atransf = exp, at = log(c(0.05, 0.25, 1, 5, 15)), rows = c(27:26, 20:18, 12:10, 4:2), header = c("Complication/Ethnicity", "Odds Ratio [95% CI]"),
                   alim = log(c(0.05, 16)))
text(-7.5, c(28, 21, 13, 5), pos = 4, c("Cardiovascular death", "Myocardial infarction", "Stroke", "Macrovascular"), font = 4, cex = 2)
text(mean(c(-4.65, -3.4)), 31, "No of events / Total", cex = 2, font = 2)
text(c(-4.65, -3.4), c(30, 29.9), c("No mutations", "Hemizygote"), cex = 2, font = 2)
segments(-4.65-0.6, 30.5, -3.4+0.6, 30.5)
text(-4.65, rev(metaplot$rows), paste0(plotdata$Ncomp.0, " / ", plotdata$N.0), col = plotdata$col, cex = 2)
text(-3.4, rev(metaplot$rows), paste0(plotdata$Ncomp.1, " / ", plotdata$N.1), col = plotdata$col, cex = 2)
addpoly(mlist$CV_death, row = 24, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$MI, row = 16, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$Stroke, row = 8, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(mlist$Macro, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(-7.5, 24, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$CV_death$I2, digits = 1)), "%, ", p[heterogeneity],
                                              .(fmtp(mlist$CV_death$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 16, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$MI$I2, digits = 1)), "%, ", p[heterogeneity],
                                              .(fmtp(mlist$MI$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 8, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$Stroke$I2, digits = 1)), "%, ", p[heterogeneity],
                                             .(fmtp(mlist$Stroke$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7.5, 0, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(mlist$Macro$I2, digits = 1)), "%, ", p[heterogeneity],
                                             .(fmtp(mlist$Macro$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
dev.off()

plotdata <- tabdata[tabdata$Sex == "Female" & ((tabdata$Study == "UKB" & tabdata$Ethnicity %in% c("Black", "Asian")) | (tabdata$Study == "G&H" & tabdata$Ethnicity == "South Asian")) &
                      tabdata$Complication %in% c("CV_death", "MI", "Stroke", "Macro"),]
plotdata$col <- cbPalette[c(6:7,4)]
png("forestplot_meta_macro_comps_female.png", 1900, 1100)
par(mar = c(5.1,4.1,0,2.1))
metaplot <- forest(x = plotdata$logOR, sei = plotdata$SE, slab = plotdata$label,
                   xlab = "Odds of developing complication (log scale)", xlim = c(-7, 4.5), ylim = c(-0.5, 32), cex = 2, col = plotdata$col,
                   atransf = exp, at = log(c(0.25, 0.5, 1, 5, 15)), rows = c(28:26, 20:18, 12:10, 4:2), header = c("Complication/Ethnicity", "Odds Ratio [95% CI]"))
text(-7, c(29, 21, 13, 5), pos = 4, c("Cardiovascular death", "Myocardial infarction", "Stroke", "Macrovascular"), font = 4, cex = 2)
text(-3.2, 32, "No of events / Total", cex = 2, font = 2)
text(c(-4.4, -3.2, -2), c(31, 30.9, 30.9), c("No mutations", "Heterozygote", "Homozygote"), cex = 2, font = 2)
segments(-4.4-0.5, 31.5, -2+0.5, 31.5)
text(-4.4, rev(metaplot$rows), paste0(plotdata$Ncomp.0, " / ", plotdata$N.0), col = plotdata$col, cex = 2)
text(-3.2, rev(metaplot$rows), paste0(plotdata$Ncomp.1, " / ", plotdata$N.1), col = plotdata$col, cex = 2)
text(-2, rev(metaplot$rows), paste0(plotdata$Ncomp.2, " / ", plotdata$N.2), col = plotdata$col, cex = 2)
addpoly(flist$CV_death, row = 24, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$MI, row = 16, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$Stroke, row = 8, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
addpoly(flist$Macro, row = 0, mlab = "", efac = 2, col = "darkgrey", border = "darkgrey")
text(-7, 24, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$CV_death$I2, digits = 1)), "%, ", p[heterogeneity],
                                            .(fmtp(flist$CV_death$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 16, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$MI$I2, digits = 1)), "%, ", p[heterogeneity],
                                            .(fmtp(flist$MI$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 8, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$Stroke$I2, digits = 1)), "%, ", p[heterogeneity],
                                           .(fmtp(flist$Stroke$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
text(-7, 0, pos = 4, cex = 2, bquote(paste("Meta-analysis (", I^2, " = ", .(fmtx(flist$Macro$I2, digits = 1)), "%, ", p[heterogeneity],
                                           .(fmtp(flist$Macro$QEp, digits = 3, pname = " ", add0 = TRUE, sep = TRUE, equal = TRUE)), ")")))
dev.off()

system("dx upload forestplot_meta_*_comps_*.png")

