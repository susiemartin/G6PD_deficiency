# Script 2 - extract phenotype data from the UK Biobank and generate variables for case definitions
# Run on higher memory requirements
# 3 January 2024

# Load required packages
library(dplyr)
library(stringr)
library(lubridate)

# Read in Harry's script to pull-out primary care data
library(devtools) 
source_url("https://raw.githubusercontent.com/hdg204/UKBB/main/UKBB_Health_Records_New_Project.R")

system("dx cd #####")

##### Prepare the phenotype data required for analysis #####

# Read in phenotype data
system("dx download /#####/baseline_participant.csv")
alldata <- read.csv("baseline_participant.csv", header = TRUE, stringsAsFactors = FALSE)

# Determine self-reported ethnicity from multiple instances
alldata$ethnicity <- alldata$Ethnic.background...Instance.0
alldata[is.na(alldata$ethnicity),]$ethnicity <- alldata[is.na(alldata$ethnicity),]$Ethnic.background...Instance.1
alldata[is.na(alldata$ethnicity),]$ethnicity <- alldata[is.na(alldata$ethnicity),]$Ethnic.background...Instance.2

# Generate census-based self-reported ethnic group variables to group together smaller ethnicities
alldata$ethnic_group <- NA
alldata[alldata$ethnicity %in% c("White", "British", "Irish", "Any other white background"),]$ethnic_group <- "White"
alldata[alldata$ethnicity %in% c("African", "Black or Black British", "Caribbean", "Any other Black background"),]$ethnic_group <- "Black"
alldata[alldata$ethnicity %in% c("Bangladeshi", "Indian", "Pakistani", "Chinese", "Any other Asian background"),]$ethnic_group <- "Asian"
alldata[alldata$ethnicity %in% c("Mixed", "White and Asian", "White and Black African", "White and Black Caribbean", "Any other mixed background"),]$ethnic_group <- "Mixed"
alldata[!is.na(alldata$ethnicity) & alldata$ethnicity == "Other ethnic group",]$ethnic_group <- "Other"

# Generate sub-ethnic group variable for sensitivity analysis
alldata$sub_ethnic_group <- NA
alldata[alldata$ethnicity %in% c("Bangladeshi", "Indian", "Pakistani"),]$sub_ethnic_group <- "South Asian"
alldata[!is.na(alldata$ethnicity) & alldata$ethnicity == "Chinese",]$sub_ethnic_group <- "East Asian"
alldata[!is.na(alldata$ethnicity) & alldata$ethnicity == "Any other Asian background",]$sub_ethnic_group <- "Other Asian"
alldata[!is.na(alldata$ethnicity) & alldata$ethnicity == "African",]$sub_ethnic_group <- "African"
alldata[!is.na(alldata$ethnicity) & alldata$ethnicity == "Caribbean",]$sub_ethnic_group <- "Caribbean"
alldata[alldata$ethnicity %in% c("Black or Black British", "Any other Black background"),]$sub_ethnic_group <- "Other black"

# Set sex as a factor variable with male as reference level
alldata$Sex <- relevel(as.factor(alldata$Sex), ref = "Male")

### Rename and generate new variables ###

# Rename main variables
colnames(alldata)[colnames(alldata) == "Glycated.haemoglobin..HbA1c....Instance.0"] <- "HbA1c"
colnames(alldata)[colnames(alldata) == "Glucose...Instance.0"] <- "Glucose"
colnames(alldata)[colnames(alldata) == "Fasting.time...Instance.0"] <- "Fasting"
colnames(alldata)[colnames(alldata) == "Body.mass.index..BMI....Instance.0"] <- "BMI"

# Generate single UK Biobank assessment centre variable
alldata$centre <- alldata$UK.Biobank.assessment.centre...Instance.0
alldata[is.na(alldata$centre),]$centre <- alldata[is.na(alldata$centre),]$UK.Biobank.assessment.centre...Instance.1
alldata[is.na(alldata$centre),]$centre <- alldata[is.na(alldata$centre),]$UK.Biobank.assessment.centre...Instance.2
alldata[is.na(alldata$centre),]$centre <- alldata[is.na(alldata$centre),]$UK.Biobank.assessment.centre...Instance.3

# Generate date of birth variable (assuming mid-point of month)
alldata$dob <- as.Date(paste0(as.character(alldata$Year.of.birth), "-", as.character(alldata$Month.of.birth), "-15"), "%Y-%b-%d")

# Generate variable for date of HbA1c reading
alldata$date_centre_0 <- as.Date(alldata$Date.of.attending.assessment.centre...Instance.0)

# Generate single age variable - for age at HbA1c reading
alldata$age <- alldata$Age.when.attended.assessment.centre...Instance.0
alldata[is.na(alldata$age),]$age <- (alldata[is.na(alldata$age),]$date_centre_0 - alldata[is.na(alldata$age),]$dob)/365.25

# Write function to identify any negative calculated ages or times and set to missing
neg_vars <- function(num_variable) {
  for (i in unique(num_variable)) {
    alldata$condition_age <- as.numeric(unlist(alldata[colnames(alldata) == i]))
    if (nrow(alldata[!is.na(alldata$condition_age) & alldata$condition_age < 0,]) > 0) {
      alldata[!is.na(alldata$condition_age) & alldata$condition_age < 0,]$condition_age <- NA
    }
    alldata <- alldata[names(alldata) != i]
    colnames(alldata)[colnames(alldata) == "condition_age"] <- i
  }
  alldata
}

alldata <- neg_vars(num_variable = "age")

### G6PD deficiency diagnoses ###

# Read in blood disorder codes for G6PD deficiency
system("dx download /#####/*")

# Identify all IDs with diagnosis of G6PD deficiency in GP/HES data
g6pd_read_codes <- NULL
for (code in c("read_2", "read_3")) {
  g6pd_read_data <- read.csv(paste0(code, "_G6PD_deficiency.txt"), header = TRUE, stringsAsFactors = FALSE, sep = "\t")
  g6pd_read_codes <- unique(c(g6pd_read_codes, g6pd_read_data[,1]))
}
g6pd_gp_ids <- read_GP(g6pd_read_codes)

g6pd_icd10_codes <- read.csv("ICD10_G6PD_deficiency.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
g6pd_icd10_ids <- read_ICD10(g6pd_icd10_codes$ICD10)
g6pd_icd9_codes <- read.csv("ICD9_G6PD_deficiency.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
g6pd_icd9_ids <- read_ICD9(g6pd_icd9_codes$Code)

g6pdids <- unique(c(g6pd_gp_ids, g6pd_icd10_ids$eid, g6pd_icd9_ids$eid))

# Generate marker variable of G6PD deficiency diagnosis
alldata$G6PD <- 0
alldata[alldata$Participant.ID %in% g6pdids,]$G6PD <- 1

### Diabetes (any type) diagnoses (prevalent at baseline visit) - loose definition (for exclusion) ###

# Read in my files of pre-prepared diabetes codes from Katie
system("dx download /#####/Diabetes/*")

# Identify all IDs with any diabetes diagnosis or prescription of diabetes medication in GP/HES data (and dates of first occurrence)
# Note: No dates linked with ICD-9 codes, so these cannot be used
diab_qof_codes <- diab_read_codes <- NULL
for (code in c("read_2", "read_3")) {
  diab_qof_codes_sub <- read.table(paste0(code, "_diabetes_qof.txt"), header = TRUE, stringsAsFactors = FALSE, sep = "\t")
  diab_read_codes_sub <- read.table(paste0(code, "_diabetes_diagnosis.txt"), header = TRUE, stringsAsFactors = FALSE, sep = "\t")
  diab_qof_codes <- unique(c(diab_qof_codes, diab_qof_codes_sub[,1]))
  diab_read_codes <- unique(c(diab_read_codes, diab_read_codes_sub[,1]))
}
diab_gp_codes <- unique(diab_qof_codes, diab_read_codes)
diab_icd_codes <- read.table("hes_icd10_diabetes.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
diab_read_drug_codes <- read.table("read_2_diabetes_drugs.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
diab_icd_drug_codes <- read.table("ICD10_diabetes_drugs.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

diab_loose_ehr_data <- first_occurence(ICD10 = c(diab_icd_codes[,1], diab_icd_drug_codes[,1]), GP = c(diab_gp_codes, diab_read_drug_codes[,1]), OPCS = "", cancer = "")
colnames(diab_loose_ehr_data)[colnames(diab_loose_ehr_data) == "date"] <- "diabetes_loose_date_EHR"
alldata <- merge(alldata, unique(diab_loose_ehr_data[names(diab_loose_ehr_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

# Write function to set UKB placeholder dates to missing or date of birth as appropriate
ukb_dates <- function(date_variable) {
  for (i in unique(date_variable)) {
    alldata$condition_date <- as.Date(unlist(alldata[colnames(alldata) == i]))
    # Find any dates of 1901-01-01 and set to missing - as before date of birth
    if (nrow(alldata[!is.na(alldata$condition_date) & alldata$condition_date == "1901-01-01",]) > 0) {
      alldata[!is.na(alldata$condition_date) & alldata$condition_date == "1901-01-01",]$condition_date <- NA
    }
    # Find any dates of 1902-02-02 or 1903-03-03 and set to date of birth - as within one month of date of birth
    if (nrow(alldata[!is.na(alldata$condition_date) & alldata$condition_date %in% c("1902-02-02", "1903-03-03"),]) > 0) {
      alldata[!is.na(alldata$condition_date) & alldata$condition_date %in% c("1902-02-02", "1903-03-03"),]$condition_date <- alldata[!is.na(alldata$condition_date) & alldata$condition_date %in% c("1902-02-02", "1903-03-03"),]$dob
    }
    alldata <- alldata[names(alldata) != i]
    colnames(alldata)[colnames(alldata) == "condition_date"] <- i
  }
  alldata
}

alldata <- ukb_dates(date_variable = "diabetes_loose_date_EHR")

# Identify those who self-reported having diabetes at baseline assessment centre visit
alldata$diabetes_loose_self <- 0
alldata[(!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.0) & alldata$Diabetes.diagnosed.by.doctor...Instance.0 == "Yes"),]$diabetes_loose_self <- 1

# Read in lists of self-reported diabetes/diabetes-related condition or diabetes medication codes
selfdiabcodes <- read.table("20002_diabetes.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
selfdrugcodes <- read.table("20003_diabetes_meds.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Read in self-reported age of non-cancer illness diagnosis
system("dx download /#####/non_cancer_illness_participant.csv")
extradata <- read.csv("non_cancer_illness_participant.csv", header = TRUE, stringsAsFactors = FALSE, fill = TRUE, na.strings = "")
alldata <- merge(alldata, extradata, by = "Participant.ID")

system("dx download /#####/non_cancer_illness_cont_participant.csv")
extradata <- read.csv("non_cancer_illness_cont_participant.csv", header = TRUE, stringsAsFactors = FALSE, fill = TRUE, na.strings = "")
alldata <- merge(alldata, extradata, by = "Participant.ID")

system("dx download /#####/treatment_medication_participant.csv")
extradata <- read.csv("treatment_medication_participant.csv", header = TRUE, stringsAsFactors = FALSE, fill = TRUE, na.strings = "")
alldata <- merge(alldata, extradata, by = "Participant.ID")

# Set to missing any negative ages of non-cancer illness diagnosis (many columns here so do in one batch)
alldata[grepl("Interpolated.Age.of.participant.when.non.cancer.illness.first.diagnosed", colnames(alldata))] <- lapply(alldata[grepl("Interpolated.Age.of.participant.when.non.cancer.illness.first.diagnosed", colnames(alldata))], function(x) replace(x, x < 0, NA))

# Identify those who self-reported having diabetes/diabetes-related conditions or taking diabetes medication
# & extract self-reported age that diabetes/diabetes-related condition was diagnosed from corresponding array
eyedis0 <- strsplit(alldata$Eye.problems.disorders...Instance.0, "[|]")
index <- which(sapply(eyedis0, FUN = function(x) "Diabetes related eye disease" %in% x))
alldata$diabetes_loose_self[index] <- 1

medall0 <- strsplit(alldata$Medication.for.cholesterol..blood.pressure..diabetes..or.take.exogenous.hormones...Instance.0, "[|]")
index <- which(sapply(medall0, FUN = function(x) "Insulin" %in% x))
alldata$diabetes_loose_self[index] <- 1

medsub0 <- strsplit(alldata$Medication.for.cholesterol..blood.pressure.or.diabetes...Instance.0, "[|]")
index <- which(sapply(medsub0, FUN = function(x) "Insulin" %in% x))
alldata$diabetes_loose_self[index] <- 1

trtmed0 <- alldata[grepl("Treatment.medication.code...Instance.0", colnames(alldata))]
index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) any(selfdrugcodes$Description %in% x)),]))
alldata$diabetes_loose_self[index] <- 1

noncan0 <- alldata[grepl("Non.cancer.illness.code..self.reported...Instance.0", colnames(alldata))]
index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(selfdiabcodes$Description %in% x)),]))
alldata$diabetes_loose_self[index] <- 1

# Identify the array/order that any diabetes/diabetes-related condition were reported - to extract corresponding age
noncan <- alldata[grepl("Non.cancer.illness.code..self.reported", colnames(alldata))]
noncan <- noncan[, order(colnames(noncan))]
age <- alldata[grepl("Interpolated.Age.of.participant.when.non.cancer.illness.first.diagnosed", colnames(alldata))]
age <- age[, order(colnames(age))]

# Write function to pull-out corresponding ages for self-reported non-cancer illnesses in array
noncancer_age <- function(disease_codes, condition_name) {
  alldata$condition_age_self <- NA
  allindex <- NULL
  for (i in unique(disease_codes)) {
    index <- which(noncan == i, arr.ind = TRUE)
    age_sub <- age[index]
    index <- data.frame(index)
    index$self_age <- age_sub
    allindex <- rbind(allindex, index)
  }
  allindex <- aggregate(self_age ~ row, data = allindex, min)
  alldata$condition_age_self[allindex$row] <- allindex$self_age
  colnames(alldata)[colnames(alldata) == "condition_age_self"] <- paste0(condition_name, "_age_self")
  alldata
}

alldata <- noncancer_age(disease_codes = selfdiabcodes$Description, condition_name = "diabetes_loose")

# Identify earliest age that diabetes was self-reported
my_min <- function(x) ifelse(!all(is.na(x)), min(x, na.rm = TRUE), NA)
alldata[grepl("Age.diabetes.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.diabetes.diagnosed", colnames(alldata))]))
alldata$diabetes_loose_age_self <- apply(alldata[grepl("Age.diabetes.diagnosed|diabetes_loose_age_self", colnames(alldata))], 1, FUN = my_min)

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$diabetes_loose_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$diabetes_loose_age_self)))

# Generate earliest date of diabetes diagnosis from recorded EHR and self-reported
alldata$diabetes_loose_date <- apply(alldata[c("diabetes_loose_date_EHR", "diabetes_loose_date_self")], 1, FUN = my_min)

# Assign IDs binary diabetes variable marker if diabetes diagnosis prior to baseline assessment centre
alldata$diabetes_loose <- 0
alldata[alldata$diabetes_loose_self == 1 |
          (!is.na(alldata$diabetes_loose_date) & !is.na(alldata$date_centre_0) & (alldata$diabetes_loose_date <= alldata$date_centre_0)),]$diabetes_loose <- 1

### Pregnancy term ###

# Read in outcome of delivery/miscarriage/termination codes - to identify if individuals were pregnant at time of sample
# Note: No dates linked with ICD-9 codes, so these cannot be used
system("dx download /#####/*")
preg_icd_codes <- read.csv("ICD10_pregnancy.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
preg_icd_codes12 <- unique(preg_icd_codes[preg_icd_codes$Term_group == 0,]$Code)
preg_icd_codes24 <- unique(preg_icd_codes[preg_icd_codes$Term_group == 1,]$Code)
preg_icd_codes40 <- unique(preg_icd_codes[preg_icd_codes$Term_group == 2,]$Code)

preg_icd_data12 <- read_ICD10(preg_icd_codes12)
preg_icd_data24 <- read_ICD10(preg_icd_codes24)
preg_icd_data40 <- read_ICD10(preg_icd_codes40)

# Read in outcome of pregnancy read codes from Minassian et al. (2019) and group into term length categories
preg_read_codes <- read.csv("Minassian_read_codes_pregnancy.csv", header = TRUE, stringsAsFactors = FALSE)
preg_read_codes$read.code <- substr(preg_read_codes$read.code, 1, nchar(preg_read_codes$read.code)-2)
preg_read_codes$duration <- NA
preg_read_codes[preg_read_codes$ectopic == 1 | preg_read_codes$molar == 1 | preg_read_codes$blighted_ovum == 1,]$duration <- 0
preg_read_codes[is.na(preg_read_codes$duration) & (preg_read_codes$miscarriage == 1 | preg_read_codes$top == 1 | preg_read_codes$top_probable == 1),]$duration <- 1
preg_read_codes[is.na(preg_read_codes$duration) & (preg_read_codes$delivery == 1 | preg_read_codes$multiple == 1 | preg_read_codes$stillbirth == 1),]$duration <- 2

preg_read_data12 <- read_GP(unique(preg_read_codes[!is.na(preg_read_codes$duration) & preg_read_codes$duration == 0,]$read.code))
preg_read_data24 <- read_GP(unique(preg_read_codes[!is.na(preg_read_codes$duration) & preg_read_codes$duration == 1,]$read.code))
preg_read_data40 <- read_GP(unique(preg_read_codes[!is.na(preg_read_codes$duration) & preg_read_codes$duration == 2,]$read.code))

# Bind HES and GP pregnancy records with end dates together
preg_read_data12$epiend <- preg_read_data12$event_dt
preg_read_data24$epiend <- preg_read_data24$event_dt
preg_read_data40$epiend <- preg_read_data40$event_dt

pregdata12 <- rbind(preg_icd_data12[c("eid", "epiend")], preg_read_data12[c("eid", "epiend")])
pregdata24 <- rbind(preg_icd_data24[c("eid", "epiend")], preg_read_data24[c("eid", "epiend")])
pregdata40 <- rbind(preg_icd_data40[c("eid", "epiend")], preg_read_data40[c("eid", "epiend")])

# Estimate start date of pregnancy based on type of pregnancy outcome
pregdata12$preg_start_date <- as.Date(pregdata12$epiend) %m-% weeks(12)
pregdata24$preg_start_date <- as.Date(pregdata24$epiend) %m-% weeks(24)
pregdata40$preg_start_date <- as.Date(pregdata40$epiend) %m-% weeks(40)
pregdata <- rbind(pregdata12, pregdata24, pregdata40)

# Estimate date of 6-weeks postpartum - when HbA1c becomes reliable again
pregdata$postpartum_date <- as.Date(pregdata$epiend) %m+% weeks(6)
alldata <- merge(alldata, pregdata[c("eid", "preg_start_date", "postpartum_date")], by.x = "Participant.ID", by.y = "eid", all.x = TRUE)
alldata <- ukb_dates(date_variable = c("preg_start_date", "postpartum_date"))

# Generate binary variable for pregnant during baseline assessment centre visit
alldata$pregnant <- 0
alldata[(!is.na(alldata$Pregnant...Instance.0) & alldata$Pregnant...Instance.0 == "Yes") |
          (!is.na(alldata$date_centre_0) & !is.na(alldata$preg_start_date) & !is.na(alldata$postpartum_date) & (alldata$date_centre_0 >= alldata$preg_start_date) & (alldata$date_centre_0 < alldata$postpartum_date)),]$pregnant <- 1

# Remove columns relating to pregnancy dates so can have one row per ID
alldata <- alldata[, -which(names(alldata) %in% c("preg_start_date", "postpartum_date"))]
alldata <- alldata[!duplicated(alldata$Participant.ID), ]

### Type 2 diabetes diagnosis - strict definition ###

## Use Harry's script to identify any diabetes diagnosis (using Katie's QOF codes)
diab_qof_data <- first_occurence(ICD10 = "", GP = diab_qof_codes, OPCS = "", cancer = "")
colnames(diab_qof_data)[colnames(diab_qof_data) == "date"] <- "t2d_date_GP"

## Use Harry's script to identify first HES occurrence of T2D diagnosis
# Note: No dates linked with ICD-9 codes, so these cannot be used - but these are "249|250" for reference
system("dx download /#####/*")
t2d_icd_codes <- read.csv("ICD10_T2D.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
t2d_icd_data <- first_occurence(ICD10 = t2d_icd_codes[,1], GP = "", OPCS = "", cancer = "")
colnames(t2d_icd_data)[colnames(t2d_icd_data) == "date"] <- "t2d_date_HES"
t2ddata <- merge(diab_qof_data[names(diab_qof_data) != "source"], t2d_icd_data[names(t2d_icd_data) != "source"], by = "eid", all = TRUE)

alldata <- merge(alldata, t2ddata, by.x = "Participant.ID", by.y = "eid", all.x = TRUE)
alldata <- ukb_dates(date_variable = c("t2d_date_GP", "t2d_date_HES"))

# Read in self-reported type 2 diabetes
alldata$t2d_self <- 0
index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) "type 2 diabetes" %in% x),]))
alldata$t2d_self[index] <- 1

alldata$t2d <- 0
alldata[!is.na(alldata$t2d_date_GP) | !is.na(alldata$t2d_date_HES) | alldata$t2d_self == 1,]$t2d <- 1

# Read in files of non-T1D/T2D exclusion codes from Katie (e.g. genetic, gestational, etc.)
diab_excl_read2_codes <- read.csv("read_2_diabetes_other_types.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
diab_excl_read3_codes <- read.csv("read_3_diabetes_other_types.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
diab_excl_read_codes <- unique(c(diab_excl_read2_codes$Code, diab_excl_read3_codes$Code))

# Read in ICD-10 non-T1D/T2D exclusion codes
diab_excl_icd_codes <- read.csv("ICD10_diabetes_other_types.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

## Use Harry's script to identify non-T1D/T2D diabetes diagnoses to exclude (using Katie's exclusion codes)
diab_excl_data <- first_occurence(ICD10 = diab_excl_icd_codes[,1], GP = diab_excl_read_codes, OPCS = "", cancer = "")

# Generate a column to identify the T1D/T2D diagnoses
alldata$t1d_or_t2d <- 0
alldata[alldata$t2d == 1 & !(alldata$Participant.ID %in% diab_excl_data$eid),]$t1d_or_t2d <- 1

## Identify insulin use (to later remove those having insulin within one year of diagnosis)

# Extract insulin prescription codes
insulin_read_codes <- unique(diab_read_drug_codes[diab_read_drug_codes$drug_substance == "insulin" | diab_read_drug_codes$drug_class1 == "insulin" | diab_read_drug_codes$drug_class2 == "insulin",]$Code)

## Use Harry's script to identify insulin GP prescriptions to exclude later (using Katie's drug codes)
insulin_gp_data <- first_occurence(ICD10 = "", GP = insulin_read_codes, OPCS = "", cancer = "")
colnames(insulin_gp_data)[colnames(insulin_gp_data) == "date"] <- "insulin_date_GP"
alldata <- merge(alldata, insulin_gp_data, by.x = "Participant.ID", by.y = "eid", all.x = TRUE)
alldata <- ukb_dates(date_variable = c("insulin_date_GP"))

## Use Harry's script to identify insulin hospital records to exclude later (using Katie's drug codes)
insulin_icd_codes <- read.csv("ICD10_insulin.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
insulin_icd_data <- first_occurence(ICD10 = insulin_icd_codes[,1], GP = "", OPCS = "", cancer = "")
colnames(insulin_icd_data)[colnames(insulin_icd_data) == "date"] <- "insulin_date_HES"
alldata <- merge(alldata, insulin_icd_data, by.x = "Participant.ID", by.y = "eid", all.x = TRUE)
alldata <- ukb_dates(date_variable = c("insulin_date_HES"))

# Read in self-reported treatment/medication data for non-baseline assessment centre visits
system("dx download /#####/treatment_med_cont_participant.csv")
extradata <- read.csv("treatment_med_cont_participant.csv", header = TRUE, stringsAsFactors = FALSE, fill = TRUE, na.strings = "")
alldata <- merge(alldata, extradata, by = "Participant.ID", all.x = TRUE)

# Read in pre-generated table of diabetes-related baseline data
system("dx download /#####/diabetes_info_participant.csv")
basedata <- read.csv("diabetes_info_participant.csv", header = TRUE, stringsAsFactors = FALSE)
alldata <- merge(alldata, basedata, by = "Participant.ID", all.x = TRUE)

# Identify those who self-reported as taking insulin at any assessment centre visit and align with date of visit - for very approximate estimate of first use
medcolnames <- c("Medication.for.cholesterol..blood.pressure..diabetes..or.take.exogenous.hormones", "Medication.for.cholesterol..blood.pressure.or.diabetes")

alldata$insulin_date_self_0 <- NA
index <- which(sapply(medall0, FUN = function(x) "Insulin" %in% x))
alldata$insulin_date_self_0[index] <- alldata$date_centre_0[index]
index <- which(sapply(medsub0, FUN = function(x) "Insulin" %in% x))
alldata$insulin_date_self_0[index] <- alldata$date_centre_0[index]
index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) "insulin product" %in% x),]))
alldata$insulin_date_self_0[index] <- alldata$date_centre_0[index]
alldata$insulin_date_self_0 <- as.Date(alldata$insulin_date_self_0)

alldata$insulin_date_self_1 <- NA
for (i in paste0(medcolnames, "...Instance.1")) {
  medall <- strsplit(alldata[,i], "[|]")
  index <- which(sapply(medall, FUN = function(x) "Insulin" %in% x))
  alldata$insulin_date_self_1[index] <- alldata$Date.of.attending.assessment.centre...Instance.1[index]
}
trtmed1 <- alldata[grepl("Treatment.medication.code...Instance.1", colnames(alldata))]
index <- as.numeric(rownames(trtmed1[apply(trtmed1, 1, function(x) "insulin product" %in% x),]))
alldata$insulin_date_self_1[index] <- alldata$Date.of.attending.assessment.centre...Instance.1[index]
alldata$insulin_date_self_1 <- as.Date(alldata$insulin_date_self_1)

alldata$insulin_date_self_2 <- NA
for (i in paste0(medcolnames, "...Instance.2")) {
  medall <- strsplit(alldata[,i], "[|]")
  index <- which(sapply(medall, FUN = function(x) "Insulin" %in% x))
  alldata$insulin_date_self_2[index] <- alldata$Date.of.attending.assessment.centre...Instance.2[index]
}
trtmed2 <- alldata[grepl("Treatment.medication.code...Instance.2", colnames(alldata))]
index <- as.numeric(rownames(trtmed2[apply(trtmed2, 1, function(x) "insulin product" %in% x),]))
alldata$insulin_date_self_2[index] <- alldata$Date.of.attending.assessment.centre...Instance.2[index]
alldata$insulin_date_self_2 <- as.Date(alldata$insulin_date_self_2)

alldata$insulin_date_self_3 <- NA
for (i in paste0(medcolnames, "...Instance.3")) {
  medall <- strsplit(alldata[,i], "[|]")
  index <- which(sapply(medall, FUN = function(x) "Insulin" %in% x))
  alldata$insulin_date_self_3[index] <- alldata$Date.of.attending.assessment.centre...Instance.3[index]
}
trtmed3 <- alldata[grepl("Treatment.medication.code...Instance.3", colnames(alldata))]
index <- as.numeric(rownames(trtmed3[apply(trtmed3, 1, function(x) "insulin product" %in% x),]))
alldata$insulin_date_self_3[index] <- alldata$Date.of.attending.assessment.centre...Instance.3[index]
alldata$insulin_date_self_3 <- as.Date(alldata$insulin_date_self_3)

# Calculate earliest estimated date of self-reported insulin use
alldata$insulin_date_self <- apply(alldata[paste0("insulin_date_self_", 0:3)], 1, FUN = my_min)

# Use earliest date of self-reported estimate insulin use and GP prescription/hospital records
alldata$insulin_date <- as.Date(apply(alldata[c("insulin_date_GP", "insulin_date_HES", "insulin_date_self")], 1, FUN = my_min))

alldata$insulin_first_year <- 0
alldata[(!is.na(alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.0) & alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.0 == "Yes") |
          (!is.na(alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.1) & alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.1 == "Yes") |
          (!is.na(alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.2) & alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.2 == "Yes") |
          (!is.na(alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.3) & alldata$Started.insulin.within.one.year.diagnosis.of.diabetes...Instance.3 == "Yes"),]$insulin_first_year <- 1

# Identify the array/order that type 2 diabetes was reported - to extract corresponding age
alldata <- noncancer_age(disease_codes = "type 2 diabetes", condition_name = "t2d")
alldata$t2d_age_self <- apply(alldata[grepl("Age.diabetes.diagnosed|t2d_age_self", colnames(alldata))], 1, FUN = my_min)

# Calculate first-occurrence age of T2D diagnosis using date of birth and first occurrence of T2D diagnosis
alldata$t2d_age_GP <- as.numeric(alldata$t2d_date_GP - alldata$dob)/365.25
alldata$t2d_age_HES <- as.numeric(alldata$t2d_date_HES - alldata$dob)/365.25
alldata <- neg_vars(num_variable = c("t2d_age_GP", "t2d_age_HES"))

# Set earliest age of T2D diagnosis to minimum of self-reported, GP and HES diagnosis ages
alldata$t2d_age <- alldata$t2d_age_self
alldata$t2d_age_origin <- NA
alldata[!is.na(alldata$t2d_age),]$t2d_age_origin <- "Selfreport"

alldata[(is.na(alldata$t2d_age) & !is.na(alldata$t2d_age_GP)) | (!is.na(alldata$t2d_age_GP) & !is.na(alldata$t2d_age) & alldata$t2d_age_GP < alldata$t2d_age),]$t2d_age_origin <- "GP"
alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "GP",]$t2d_age <- alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "GP",]$t2d_age_GP

# Set earliest age of diagnosis to minimum of self-reported and GP diagnosis ages (for age of diagnosis analysis)
alldata$t2d_age_GP_self_origin <- alldata$t2d_age_origin
alldata$t2d_age_GP_self_min <- alldata$t2d_age

alldata[(is.na(alldata$t2d_age) & !is.na(alldata$t2d_age_HES)) | (!is.na(alldata$t2d_age_HES) & !is.na(alldata$t2d_age) & alldata$t2d_age_HES < alldata$t2d_age),]$t2d_age_origin <- "HES"
alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "HES",]$t2d_age <- alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "HES",]$t2d_age_HES

# Generate binary variables to indicate whether diagnosis was provided in self-reported, GP or HES data
alldata$t2d_GP <- alldata$t2d_HES <- 0
alldata[!is.na(alldata$t2d_age_GP),]$t2d_GP <- 1
alldata[!is.na(alldata$t2d_age_HES),]$t2d_HES <- 1

# Estimate date of self-reported T2D diagnosis using date of birth and age of diagnosis
alldata$t2d_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$t2d_age_self)))

# Create variable for earliest (recorded or estimated) date of T2D diagnosis
alldata$t2d_date <- alldata$t2d_date_self
alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "GP",]$t2d_date <- alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "GP",]$t2d_date_GP
alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "HES",]$t2d_date <- alldata[!is.na(alldata$t2d_age_origin) & alldata$t2d_age_origin == "HES",]$t2d_date_HES

alldata$t2d_date_GP_self_min <- alldata$t2d_date_self
alldata[!is.na(alldata$t2d_age_GP_self_origin) & alldata$t2d_age_GP_self_origin == "GP",]$t2d_date_GP_self_min <- alldata[!is.na(alldata$t2d_age_GP_self_origin) & alldata$t2d_age_GP_self_origin == "GP",]$t2d_date_GP

# Generate binary variable to identify whether diagnosed with diabetes BEFORE UK Biobank assessment centre
alldata$t2d_before_centre <- 0
alldata[!is.na(alldata$t2d_date) & !is.na(alldata$date_centre_0) & (alldata$t2d_date <= alldata$date_centre_0),]$t2d_before_centre <- 1

# Make binary variable to define if had insulin within one year of diagnosis
alldata$insulin_first_year2 <- 0
alldata$years_to_insulin <- as.numeric(alldata$insulin_date - alldata$t2d_date)/365.25
alldata <- neg_vars(num_variable = c("years_to_insulin"))

alldata[!is.na(alldata$years_to_insulin) & alldata$years_to_insulin < 1,]$insulin_first_year2 <- 1
alldata[alldata$insulin_first_year2 == 1,]$insulin_first_year <- 1

# Create a T2D indicator variable (with and without <35y age restriction)
alldata$t2d_anyage <- 0
alldata[alldata$t2d == 1 & alldata$t1d_or_t2d == 1 & !is.na(alldata$insulin_first_year) & alldata$insulin_first_year == 0,]$t2d_anyage <- 1

alldata$t2d_over35 <- 0
alldata[alldata$t2d_anyage == 1 & !is.na(alldata$t2d_age) & alldata$t2d_age >= 36,]$t2d_over35 <- 1

# Set age and date of T2D diagnosis missing if T2D binary variable is zero
alldata[alldata$t2d_anyage == 0,]$t2d_age <- NA
alldata[alldata$t2d_anyage == 0,]$t2d_date <- NA

### Diabetes (any type) diagnoses (prevalent at baseline visit) - strict definition (for inclusion) ###

## Use Harry's script to identify first HES occurrence of diabetes diagnosis
diab_strict_ehr_data <- first_occurence(ICD10 = diab_icd_codes[,1], GP = diab_qof_codes, OPCS = "", cancer = "")
colnames(diab_strict_ehr_data)[colnames(diab_strict_ehr_data) == "date"] <- "diabetes_strict_date_EHR"
alldata <- merge(alldata, unique(diab_strict_ehr_data[names(diab_strict_ehr_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "diabetes_strict_date_EHR")

# Identify those who self-reported having diabetes at baseline assessment centre visit
alldata$diabetes_strict_self <- 0
alldata[(!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.0) & alldata$Diabetes.diagnosed.by.doctor...Instance.0 == "Yes"),]$diabetes_strict_self <- 1

# Identify those who self-reported having diabetes/diabetes-related conditions & extract self-reported age that diabetes/diabetes-related condition was diagnosed from corresponding array
index <- which(sapply(eyedis0, FUN = function(x) "Diabetes related eye disease" %in% x))
alldata$diabetes_strict_self[index] <- 1

index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(selfdiabcodes$Description %in% x)),]))
alldata$diabetes_strict_self[index] <- 1

# Identify the array/order that any diabetes/diabetes-related condition were reported - to extract corresponding age
alldata <- noncancer_age(disease_codes = selfdiabcodes$Description, condition_name = "diabetes_strict")

# Identify earliest age that diabetes was self-reported
alldata$diabetes_strict_age_self <- apply(alldata[grepl("Age.diabetes.diagnosed|diabetes_strict_age_self", colnames(alldata))], 1, FUN = my_min)

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$diabetes_strict_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$diabetes_strict_age_self)))

# Generate earliest date of diabetes diagnosis from recorded EHR and self-reported
alldata$diabetes_strict_date <- apply(alldata[c("diabetes_strict_date_EHR", "diabetes_strict_date_self")], 1, FUN = my_min)

# Assign IDs binary prevalent diabetes variable marker if diabetes diagnosis prior to baseline assessment centre
alldata$diabetes_strict_prev <- 0
alldata[alldata$diabetes_strict_self == 1 |
          (!is.na(alldata$diabetes_strict_date) & !is.na(alldata$date_centre_0) & (alldata$diabetes_strict_date <= alldata$date_centre_0)),]$diabetes_strict_prev <- 1

### Diabetes (any type) diagnoses (incident since baseline visit) - strict definition (for inclusion) ###

# Identify those who self-reported having diabetes at any assessment centre visit
alldata$diabetes_strict_inc_self <- 0
alldata[(!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.0) & alldata$Diabetes.diagnosed.by.doctor...Instance.0 == "Yes") |
          (!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.1) & alldata$Diabetes.diagnosed.by.doctor...Instance.1 == "Yes") |
          (!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.2) & alldata$Diabetes.diagnosed.by.doctor...Instance.2 == "Yes") |
          (!is.na(alldata$Diabetes.diagnosed.by.doctor...Instance.3) & alldata$Diabetes.diagnosed.by.doctor...Instance.3 == "Yes"),]$diabetes_strict_inc_self <- 1

# Identify those who self-reported having diabetes/diabetes-related conditions & extract self-reported age that diabetes/diabetes-related condition was diagnosed from corresponding array
for (i in paste0("Eye.problems.disorders...Instance.", 0:3)) {
  eyedis <- strsplit(alldata[,i], "[|]")
  index <- which(sapply(eyedis, FUN = function(x) "Diabetes related eye disease" %in% x))
  alldata$diabetes_strict_inc_self[index] <- 1
}

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) any(selfdiabcodes$Description %in% x)),]))
alldata$diabetes_strict_inc_self[index] <- 1

# Assign IDs binary incident diabetes variable marker if diabetes diagnosis since baseline assessment centre
alldata$diabetes_strict_inc <- 0
alldata[alldata$diabetes_strict_inc_self == 1 | !is.na(alldata$diabetes_strict_date_EHR),]$diabetes_strict_inc <- 1
alldata[alldata$diabetes_strict_prev == 1,]$diabetes_strict_inc <- 0

### Microvascular diabetic complications diagnosis ###

# Read in my files of pre-prepared HES codes for microvascular diabetic complications
system("dx download /#####/*")
system("dx download /#####/*")
system("dx download /#####/*")

# Read in ICD codes for microvascular diabetic complications
ret_icd_codes <- read.table("ICD10_all_retinopathy.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
dkd_icd_codes <- read.table("ICD10_diabetic_kidney_disease.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
neur_icd_codes <- read.csv("diabetic_neuropathy_icd10.csv", header = TRUE, stringsAsFactors = FALSE)

# Find the IDs that have each microvascular complication in their HES records
ret_icd_ids <- read_ICD10(ret_icd_codes[,1])
dkd_icd_ids <- read_ICD10(dkd_icd_codes[,1])
neur_icd_ids <- read_ICD10(neur_icd_codes[,1])

# Generate binary outcome variable for each microvascular complication in HES records
alldata$ret_HES <- 0
alldata[alldata$Participant.ID %in% ret_icd_ids$eid,]$ret_HES <- 1
alldata$DKD_HES <- 0
alldata[alldata$Participant.ID %in% dkd_icd_ids$eid,]$DKD_HES <- 1
alldata$neur_HES <- 0
alldata[alldata$Participant.ID %in% neur_icd_ids$eid,]$neur_HES <- 1

# Read in OPCS codes for microvascular diabetic complications
ret_opcs_codes <- read.csv("MULTIPLY_OPCS4_diab_eye.csv", header = TRUE, stringsAsFactors = FALSE)

# Find the IDs that have each microvascular complication in their OPCS records
ret_opcs_ids <- read_OPCS(ret_opcs_codes[,2])

# Generate binary outcome variable for each microvascular complication in OPCS records
alldata$ret_OPCS <- 0
alldata[alldata$Participant.ID %in% ret_opcs_ids$eid,]$ret_OPCS <- 1

# Identify those who self-reported having microvascular diabetes complications
alldata$ret_self <- alldata$DKD_self <- alldata$neur_self <- 0

for (i in paste0("Eye.problems.disorders...Instance.", 0:3)) {
  eyedis <- strsplit(alldata[,i], "[|]")
  index <- which(sapply(eyedis, FUN = function(x) "Diabetes related eye disease" %in% x))
  alldata$ret_self[index] <- 1
}

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) "diabetic eye disease" %in% x),]))
alldata$ret_self[index] <- 1

alldata[grepl("Age.when.diabetes.related.eye.disease.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.when.diabetes.related.eye.disease.diagnosed", colnames(alldata))]))
alldata[!is.na(alldata$Age.when.diabetes.related.eye.disease.diagnosed...Instance.0) | !is.na(alldata$Age.when.diabetes.related.eye.disease.diagnosed...Instance.1)  |
          !is.na(alldata$Age.when.diabetes.related.eye.disease.diagnosed...Instance.2) | !is.na(alldata$Age.when.diabetes.related.eye.disease.diagnosed...Instance.3),]$ret_self <- 1

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) "diabetic nephropathy" %in% x),]))
alldata$DKD_self[index] <- 1

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) "diabetic neuropathy/ulcers" %in% x),]))
alldata$neur_self[index] <- 1

alldata[!is.na(alldata$Ever.had.diabetic.neuropathy) & alldata$Ever.had.diabetic.neuropathy == "Yes",]$neur_self <- 1

# Combine HES and self-reported complications into combined variables
alldata$ret_HES_self <- alldata$ret_HES
alldata$DKD_HES_self <- alldata$DKD_HES
alldata$neur_HES_self <- alldata$neur_HES
alldata[(alldata$ret_OPCS == 1) | (alldata$ret_self == 1),]$ret_HES_self <- 1
alldata[alldata$DKD_self == 1,]$DKD_HES_self <- 1
alldata[alldata$neur_self == 1,]$neur_HES_self <- 1

alldata$micro_HES <- alldata$micro_OPCS <- alldata$micro_self <- alldata$micro_HES_self <- 0
alldata[(alldata$ret_HES == 1) | (alldata$DKD_HES == 1) | (alldata$neur_HES == 1),]$micro_HES <- 1
alldata[alldata$ret_OPCS == 1,]$micro_OPCS <- 1
alldata[(alldata$ret_self == 1) | (alldata$DKD_self == 1) | (alldata$neur_self == 1),]$micro_self <- 1
alldata[(alldata$ret_HES_self == 1) | (alldata$DKD_HES_self == 1) | (alldata$neur_HES_self == 1),]$micro_HES_self <- 1

### Macrovascular diabetic complications (using MACE) diagnosis ###

# Read in my files of pre-prepared read/HES codes for macrovascular diabetic complications (using MACE)
system("dx download /#####/*")
system("dx download /#####/*")
system("dx download /#####/*")

# Read in ICD codes for macrovascular diabetic complications (using MACE)
cvdeath_icd_codes <- read.csv("exeter_icd10_cv_death.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
mi_icd_codes <- read.csv("exeter_icd10_myocardialinfarction.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
stroke_icd_codes <- read.csv("exeter_icd10_stroke.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Find death records containing cardiovascular causes (as either primary or other cause of death recorded)
cvdeath_icd_ids <- read_death(cvdeath_icd_codes[,1])

# Find the IDs that have each macrovascular complication in their HES records
mi_icd_ids <- read_ICD10(mi_icd_codes[,1])
stroke_icd_ids <- read_ICD10(stroke_icd_codes[,1])

# Generate binary outcome variable for each microvascular complication in HES records
alldata$CV_death <- 0
alldata[alldata$Participant.ID %in% cvdeath_icd_ids$eid,]$CV_death <- 1
alldata$MI_HES <- 0
alldata[alldata$Participant.ID %in% mi_icd_ids$eid,]$MI_HES <- 1
alldata$stroke_HES <- 0
alldata[alldata$Participant.ID %in% stroke_icd_ids$eid,]$stroke_HES <- 1

# Identify those who self-reported having macrovascular diabetes complications
mi_self_codes <- c("heart attack/myocardial infarction")
stroke_self_codes <- c("subarachnoid haemorrhage", "brain haemorrhage", "ischaemic stroke")
alldata$MI_self <- alldata$stroke_self <- 0

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) any(mi_self_codes %in% x)),]))
alldata$MI_self[index] <- 1

index <- as.numeric(rownames(noncan[apply(noncan, 1, function(x) any(stroke_self_codes %in% x)),]))
alldata$stroke_self[index] <- 1

# Generate variable for self-reported MI
alldata$Date.of.myocardial.infarction <- as.Date(alldata$Date.of.myocardial.infarction)
alldata[grepl("Age.heart.attack.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.heart.attack.diagnosed", colnames(alldata))]))
alldata[!is.na(alldata$Date.of.myocardial.infarction) | !is.na(alldata$Age.heart.attack.diagnosed...Instance.0) | !is.na(alldata$Age.heart.attack.diagnosed...Instance.1)  |
          !is.na(alldata$Age.heart.attack.diagnosed...Instance.2) | !is.na(alldata$Age.heart.attack.diagnosed...Instance.3),]$MI_self <- 1

# Generate variable for self-reported stroke
alldata$Date.of.stroke <- as.Date(alldata$Date.of.stroke)
alldata$Date.of.ischaemic.stroke <- as.Date(alldata$Date.of.ischaemic.stroke)
alldata[!is.na(alldata$Date.of.stroke) | !is.na(alldata$Date.of.ischaemic.stroke),]$stroke_self <- 1

# Combine HES and self-reported complications into combined variables
alldata$MI_HES_self <- alldata$MI_HES
alldata$stroke_HES_self <- alldata$stroke_HES
alldata[alldata$MI_self == 1,]$MI_HES_self <- 1
alldata[alldata$stroke_self == 1,]$stroke_HES_self <- 1

alldata$macro_HES <- alldata$macro_self <- alldata$macro_HES_self <- 0
alldata[(alldata$MI_HES == 1) | (alldata$stroke_HES == 1) | (alldata$CV_death == 1),]$macro_HES <- 1
alldata[(alldata$MI_self == 1) | (alldata$stroke_self == 1),]$macro_self <- 1
alldata[(alldata$MI_HES_self == 1) | (alldata$stroke_HES_self == 1) | (alldata$CV_death == 1),]$macro_HES_self <- 1

### Any (microvascular or macrovascular) diabetic complications ###

# Generate binary outcome variables for any (microvascular or macrovascular) complications
alldata$comps_HES <- alldata$comps_OPCS <- alldata$comps_self <- alldata$comps_HES_self <- 0
alldata[alldata$micro_HES == 1 | alldata$macro_HES == 1,]$comps_HES <- 1
alldata[alldata$micro_OPCS == 1,]$comps_OPCS <- 1
alldata[alldata$micro_self == 1 | alldata$macro_self == 1,]$comps_self <- 1
alldata[alldata$micro_HES_self == 1 | alldata$macro_HES_self == 1,]$comps_HES_self <- 1

### Read in QDiabetes risk score variables ###

system("dx download /#####/DUK_risk_score_participant.csv")
dukdata <- read.csv("DUK_risk_score_participant.csv", header = TRUE, stringsAsFactors = FALSE)
alldata <- merge(alldata, dukdata, by = "Participant.ID", all.x = TRUE)

# Generate variable to denote family history of diabetes
alldata$fam_hist_diab <- 0
alldata[grepl("Diabetes", alldata$Illnesses.of.father...Instance.0) | grepl("Diabetes", alldata$Illnesses.of.mother...Instance.0) | grepl("Diabetes", alldata$Illnesses.of.siblings...Instance.0),]$fam_hist_diab <- 1

### High blood pressure/hypertension diagnoses (prevalent at baseline visit) ###

# Read in my files of pre-prepared hypertension codes
system("dx download /#####/*")

# Identify all IDs with any hypertension diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
hyp_icd_codes <- read.csv("MULTIPLY_ICD10_hypertension.csv", header = TRUE, stringsAsFactors = FALSE)
hyp_icd_data <- first_occurence(ICD10 = hyp_icd_codes[,2], GP = "", OPCS = "", cancer = "")
colnames(hyp_icd_data)[colnames(hyp_icd_data) == "date"] <- "hypertension_date_HES"
alldata <- merge(alldata, unique(hyp_icd_data[names(hyp_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

# Identify all IDs with any hypertension diagnosis in OPCS data (and dates of first occurrence)
hyp_opcs_codes <- read.csv("MULTIPLY_OPCS4_hypertension.csv", header = TRUE, stringsAsFactors = FALSE)
hyp_opcs_data <- first_occurence(ICD10 = "", GP = "", OPCS = hyp_opcs_codes[,2], cancer = "")
colnames(hyp_opcs_data)[colnames(hyp_opcs_data) == "date"] <- "hypertension_date_OPCS"
alldata <- merge(alldata, unique(hyp_opcs_data[names(hyp_opcs_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = c("hypertension_date_HES", "hypertension_date_OPCS"))

# Identify those who self-reported having high blood pressure/hypertension at baseline assessment centre visit
alldata$high_blood_pres_self <- 0
alldata[grepl("High blood pressure", alldata$Vascular.heart.problems.diagnosed.by.doctor...Instance.0),]$high_blood_pres_self <- 1

# Read in lists of self-reported high blood pressure/hypertension or high blood pressure medication codes
hyp_self_codes <- read.table("20002_hypertension.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
hyp_drug_codes <- read.table("20003_blood_pressure_meds.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Identify those who self-reported having high blood pressure/hypertension or taking high blood pressure medication
# & extract self-reported age that high blood pressure/hypertension was diagnosed from corresponding array
index <- which(sapply(medall0, FUN = function(x) "Blood pressure medication" %in% x))
alldata$high_blood_pres_self[index] <- 1

index <- which(sapply(medsub0, FUN = function(x) "Blood pressure medication" %in% x))
alldata$high_blood_pres_self[index] <- 1

index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) any(hyp_drug_codes$Description %in% x)),]))
alldata$high_blood_pres_self[index] <- 1

index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(hyp_self_codes$Description %in% x)),]))
alldata$high_blood_pres_self[index] <- 1

alldata <- noncancer_age(disease_codes = hyp_self_codes$Description, condition_name = "hypertension")

alldata[grepl("Age.high.blood.pressure.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.high.blood.pressure.diagnosed", colnames(alldata))]))
alldata$high_blood_pres_age_self <- apply(alldata[grepl("Age.high.blood.pressure.diagnosed|hypertension_age_self", colnames(alldata))], 1, FUN = my_min)

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$high_blood_pres_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$high_blood_pres_age_self)))

# Generate earliest date of high blood pressure/hypertension diagnosis from recorded EHR, OPCS and self-reported
alldata$high_blood_pres_date <- apply(alldata[c("hypertension_date_HES", "hypertension_date_OPCS", "high_blood_pres_date_self")], 1, FUN = my_min)

# Assign IDs binary high blood pressure variable marker if high blood pressure/hypertension diagnosis prior to baseline assessment centre
alldata$high_blood_pres <- 0
alldata[alldata$high_blood_pres_self == 1 |
          (!is.na(alldata$high_blood_pres_date) & !is.na(alldata$date_centre_0) & (alldata$high_blood_pres_date <= alldata$date_centre_0)),]$high_blood_pres <- 1

system("dx download /#####/QDiabetes_risk_score_participant.csv")
qdiabdata <- read.csv("QDiabetes_risk_score_participant.csv", header = TRUE, stringsAsFactors = FALSE, fill = TRUE, na.strings = "")
alldata <- merge(alldata, qdiabdata, by = "Participant.ID", all.x = TRUE)

colnames(alldata)[colnames(alldata) == "Townsend.deprivation.index.at.recruitment"] <- "TDI"

## Generate variable for smoking status
alldata$smoke_status <- NA

# Non-smokers
alldata[(!is.na(alldata$Ever.smoked...Instance.0) & alldata$Ever.smoked...Instance.0 == "No") |
          (!is.na(alldata$Ever.smoked...Instance.1) & alldata$Ever.smoked...Instance.1 == "No") |
          (!is.na(alldata$Ever.smoked...Instance.2) & alldata$Ever.smoked...Instance.2 == "No") |
          (!is.na(alldata$Ever.smoked...Instance.3) & alldata$Ever.smoked...Instance.3 == "No"),]$smoke_status <- "Non"

alldata[(!is.na(alldata$Smoking.status...Instance.0) & alldata$Smoking.status...Instance.0 == "Never") |
          (!is.na(alldata$Smoking.status...Instance.1) & alldata$Smoking.status...Instance.1 == "Never") |
          (!is.na(alldata$Smoking.status...Instance.2) & alldata$Smoking.status...Instance.2 == "Never") |
          (!is.na(alldata$Smoking.status...Instance.3) & alldata$Smoking.status...Instance.3 == "Never"),]$smoke_status <- "Non"

alldata[(!is.na(alldata$Past.tobacco.smoking...Instance.0) & alldata$Past.tobacco.smoking...Instance.0 == "I have never smoked") |
          (!is.na(alldata$Past.tobacco.smoking...Instance.1) & alldata$Past.tobacco.smoking...Instance.1 == "I have never smoked") |
          (!is.na(alldata$Past.tobacco.smoking...Instance.2) & alldata$Past.tobacco.smoking...Instance.2 == "I have never smoked") |
          (!is.na(alldata$Past.tobacco.smoking...Instance.3) & alldata$Past.tobacco.smoking...Instance.3 == "I have never smoked"),]$smoke_status <- "Non"

# Ex-smokers
alldata[!is.na(alldata$Smoking.status...Instance.0) & alldata$Smoking.status...Instance.0 == "Previous",]$smoke_status <- "Ex"

alldata[!is.na(alldata$Past.tobacco.smoking...Instance.0) & alldata$Past.tobacco.smoking...Instance.0 %in% c("Smoked occasionally", "Smoked on most or all days"),]$smoke_status <- "Ex"

alldata[!is.na(alldata$Previously.smoked.cigarettes.on.most.all.days...Instance.0) & alldata$Previously.smoked.cigarettes.on.most.all.days...Instance.0 == "Yes",]$smoke_status <- "Ex"

# Light smokers
alldata[!is.na(alldata$Current.tobacco.smoking...Instance.0) & alldata$Current.tobacco.smoking...Instance.0 == "Only occasionally",]$smoke_status <- "Light"

alldata[!is.na(alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0) & alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 < 10,]$smoke_status <- "Light"

# Moderate smokers
alldata[!is.na(alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0) & alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 >= 10 &
          alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 < 20,]$smoke_status <- "Moderate"

# Heavy smokers
alldata[!is.na(alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0) & alldata$Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 >= 20,]$smoke_status <- "Heavy"

## History of cardiovascular disease (prevalent at baseline visit)

# Read in my files of pre-prepared cardiovascular disease codes
system("dx download /#####/*")

# Identify all IDs with any cardiovascular disease diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
cvd_icd_codes <- read.csv("LSHTM_CVD_ICD10_codes.csv", header = TRUE, stringsAsFactors = FALSE)

cvd_icd_data <- first_occurence(ICD10 = unique(cvd_icd_codes$icd), GP = "", OPCS = "", cancer = "")
colnames(cvd_icd_data)[colnames(cvd_icd_data) == "date"] <- "CVD_date_HES"
alldata <- merge(alldata, unique(cvd_icd_data[names(cvd_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

# Identify all IDs with any cardiovascular disease diagnosis in OPCS data (and dates of first occurrence)
cvd_opcs_codes <- read.csv("MULTIPLY_OPCS4_CHD.csv", header = TRUE, stringsAsFactors = FALSE)

cvd_opcs_data <- first_occurence(ICD10 = "", GP = "", OPCS = unique(cvd_opcs_codes[,2]), cancer = "")
colnames(cvd_opcs_data)[colnames(cvd_opcs_data) == "date"] <- "CVD_date_OPCS"
alldata <- merge(alldata, unique(cvd_opcs_data[names(cvd_opcs_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = c("CVD_date_HES", "CVD_date_OPCS"))

# Identify those who self-reported having cardiovascular disease at baseline assessment centre visit
alldata$CVD_self <- 0
alldata[grepl("Heart attack", alldata$Vascular.heart.problems.diagnosed.by.doctor...Instance.0),]$CVD_self <- 1
alldata[grepl("Stroke", alldata$Vascular.heart.problems.diagnosed.by.doctor...Instance.0),]$CVD_self <- 1

# Read in lists of self-reported cardiovascular disease codes
system("dx download /#####/20002_cvd.txt")
cvd_self_codes <- read.csv("20002_cvd.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Identify those who self-reported having cardiovascular disease
# & extract self-reported age that cardiovascular disease was diagnosed from corresponding array
index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(cvd_self_codes$Description %in% x)),]))
alldata$CVD_self[index] <- 1

alldata <- noncancer_age(disease_codes = cvd_self_codes$Description, condition_name = "CVD")

alldata[grepl("Age.heart.attack.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.heart.attack.diagnosed", colnames(alldata))]))
alldata[grepl("Age.stroke.diagnosed", colnames(alldata))] <- as.numeric(unlist(alldata[grepl("Age.stroke.diagnosed", colnames(alldata))]))
alldata$CVD_age_self <- apply(alldata[grepl("Age.heart.attack.diagnosed|Age.stroke.diagnosed|CVD_age_self", colnames(alldata))], 1, FUN = my_min)

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$CVD_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$CVD_age_self)))

alldata <- ukb_dates(date_variable = c("Date.of.stroke", "Date.of.ischaemic.stroke", "Date.of.intracerebral.haemorrhage"))

# Generate earliest date of cardiovascular disease diagnosis from recorded EHR and self-reported
alldata$CVD_date <- apply(alldata[c("CVD_date_HES", "CVD_date_OPCS", "CVD_date_self", "Date.of.stroke", "Date.of.ischaemic.stroke", "Date.of.intracerebral.haemorrhage")], 1, FUN = my_min)

# Assign IDs binary cardiovascular disease variable marker if cardiovascular disease diagnosis prior to baseline assessment centre
alldata$CVD <- 0
alldata[alldata$CVD_self == 1 |
          (!is.na(alldata$CVD_date) & !is.na(alldata$date_centre_0) & (alldata$CVD_date <= alldata$date_centre_0)),]$CVD <- 1

## History of gestational diabetes (prevalent at baseline visit)

# Read in my files of pre-prepared gestational diabetes codes
system("dx download /#####/*")

# Identify all IDs with any gestational diabetes diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
gest_icd_codes <- read.csv("ICD10_gestational_diabetes.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

gest_icd_data <- first_occurence(ICD10 = unique(gest_icd_codes$Code), GP = "", OPCS = "", cancer = "")
colnames(gest_icd_data)[colnames(gest_icd_data) == "date"] <- "gest_diabetes_date_HES"
alldata <- merge(alldata, unique(gest_icd_data[names(gest_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "gest_diabetes_date_HES")

# Identify those who self-reported having gestational diabetes at baseline assessment centre visit
alldata$gest_diabetes_self <- 0
alldata[!is.na(alldata$Gestational.diabetes.only..pilot....Instance.0) & alldata$Gestational.diabetes.only..pilot....Instance.0 == "Yes",]$gest_diabetes_self <- 1
alldata[!is.na(alldata$Gestational.diabetes.only...Instance.0) & alldata$Gestational.diabetes.only...Instance.0 == "Yes",]$gest_diabetes_self <- 1

# Read in lists of self-reported gestational diabetes codes
gest_self_codes <- read.csv("20002_gestational_diabetes.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Identify those who self-reported having gestational diabetes
# & extract self-reported age that gestational diabetes was diagnosed from corresponding array
index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(gest_self_codes$Description %in% x)),]))
alldata$gest_diabetes_self[index] <- 1

alldata <- noncancer_age(disease_codes = gest_self_codes$Description, condition_name = "gest_diabetes")

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$gest_diabetes_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$gest_diabetes_age_self)))

# Generate earliest date of gestational diabetes diagnosis from recorded EHR and self-reported
alldata$gest_diabetes_date <- apply(alldata[c("gest_diabetes_date_HES", "gest_diabetes_date_self")], 1, FUN = my_min)

# Assign IDs binary gestational diabetes variable marker if gestational diabetes diagnosis prior to baseline assessment centre
alldata$gest_diabetes <- 0
alldata[alldata$gest_diabetes_self == 1 |
          (!is.na(alldata$gest_diabetes_date) & !is.na(alldata$date_centre_0) & (alldata$gest_diabetes_date <= alldata$date_centre_0)),]$gest_diabetes <- 1

## History of polycystic ovary syndrome (PCOS) (prevalent at baseline visit)

# Read in my files of pre-prepared PCOS codes
system("dx download /#####/*")

# Identify all IDs with any PCOS diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
pcos_icd_codes <- read.csv("MULTIPLY_ICD10_PCOS.csv", header = TRUE, stringsAsFactors = FALSE)

pcos_icd_data <- first_occurence(ICD10 = unique(pcos_icd_codes$ICD10code), GP = "", OPCS = "", cancer = "")
colnames(pcos_icd_data)[colnames(pcos_icd_data) == "date"] <- "PCOS_date_HES"
alldata <- merge(alldata, unique(pcos_icd_data[names(pcos_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "PCOS_date_HES")

# Identify those who self-reported having PCOS at baseline assessment centre visit
alldata$PCOS_self <- 0

# Read in lists of self-reported PCOS codes
pcos_self_codes <- read.csv("20002_PCOS.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Identify those who self-reported having PCOS
# & extract self-reported age that PCOS was diagnosed from corresponding array
index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(pcos_self_codes$Description %in% x)),]))
alldata$PCOS_self[index] <- 1

alldata <- noncancer_age(disease_codes = pcos_self_codes$Description, condition_name = "PCOS")

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$PCOS_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$PCOS_age_self)))

# Generate earliest date of PCOS diagnosis from recorded EHR and self-reported
alldata$PCOS_date <- apply(alldata[c("PCOS_date_HES", "PCOS_date_self")], 1, FUN = my_min)

# Assign IDs binary PCOS variable marker if PCOS diagnosis prior to baseline assessment centre
alldata$PCOS <- 0
alldata[alldata$PCOS_self == 1 |
          (!is.na(alldata$PCOS_date) & !is.na(alldata$date_centre_0) & (alldata$PCOS_date <= alldata$date_centre_0)),]$PCOS <- 1

## History of learning disabilities (prevalent at baseline visit)

# Read in my files of pre-prepared learning disabilities codes
system("dx download /#####/*")

# Identify all IDs with any learning disabilities diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
learn_dis_icd_codes <- read.csv("MULTIPLY_ICD10_learning_disability.csv", header = TRUE, stringsAsFactors = FALSE)

learn_dis_icd_data <- first_occurence(ICD10 = unique(learn_dis_icd_codes$ICD10code), GP = "", OPCS = "", cancer = "")
colnames(learn_dis_icd_data)[colnames(learn_dis_icd_data) == "date"] <- "learn_disability_date_HES"
alldata <- merge(alldata, unique(learn_dis_icd_data[names(learn_dis_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "learn_disability_date_HES")

# Assign IDs binary learning disabilities variable marker if learning disabilities diagnosis prior to baseline assessment centre
alldata$learn_disability <- 0
alldata[!is.na(alldata$learn_disability_date_HES) & !is.na(alldata$date_centre_0) & (alldata$learn_disability_date_HES <= alldata$date_centre_0),]$learn_disability <- 1

## History of schizophrenia or bipolar affective disorder (prevalent at baseline visit)

# Read in my files of pre-prepared schizophrenia or bipolar affective disorder codes
system("dx download /#####/*")

# Identify all IDs with any schizophrenia or bipolar affective disorder diagnosis in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
schiz_icd_codes <- read.csv("MULTIPLY_ICD10_schizophrenia.csv", header = TRUE, stringsAsFactors = FALSE)
bipolar_icd_codes <- read.csv("MULTIPLY_ICD10_BAD.csv", header = TRUE, stringsAsFactors = FALSE)

schiz_bipolar_icd_data <- first_occurence(ICD10 = unique(c(schiz_icd_codes$ICD10code, bipolar_icd_codes$ICD10code)), GP = "", OPCS = "", cancer = "")
colnames(schiz_bipolar_icd_data)[colnames(schiz_bipolar_icd_data) == "date"] <- "schiz_bipolar_date_HES"
alldata <- merge(alldata, unique(schiz_bipolar_icd_data[names(schiz_bipolar_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "schiz_bipolar_date_HES")

# Identify those who self-reported having schizophrenia or bipolar affective disorder at baseline assessment centre visit
alldata$schiz_bipolar_self <- 0

# Read in lists of self-reported schizophrenia or bipolar affective disorder codes
schiz_self_codes <- read.csv("20002_schizophrenia.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
bipolar_self_codes <- read.csv("20002_bipolar_affective_disorder.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Identify those who self-reported having schizophrenia or bipolar affective disorder
# & extract self-reported age that schizophrenia or bipolar affective disorder was diagnosed from corresponding array
index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(schiz_self_codes$Description %in% x)),]))
alldata$schiz_bipolar_self[index] <- 1

index <- as.numeric(rownames(noncan0[apply(noncan0, 1, function(x) any(bipolar_self_codes$Description %in% x)),]))
alldata$schiz_bipolar_self[index] <- 1

alldata <- noncancer_age(disease_codes = c(schiz_self_codes$Description, bipolar_self_codes$Description), condition_name = "schiz_bipolar")

# Estimate date of self-diagnosis from age of self-diagnosis
alldata$schiz_bipolar_date_self <- as.Date(alldata$dob %m+% years(floor(alldata$schiz_bipolar_age_self)))

# Generate earliest date of schizophrenia or bipolar affective disorder diagnosis from recorded EHR and self-reported
alldata$schiz_bipolar_date <- apply(alldata[c("schiz_bipolar_date_HES", "schiz_bipolar_date_self")], 1, FUN = my_min)

# Assign IDs binary schizophrenia or bipolar affective disorder variable marker if schizophrenia or bipolar affective disorder diagnosis prior to baseline assessment centre
alldata$schiz_bipolar <- 0
alldata[alldata$schiz_bipolar_self == 1 |
          (!is.na(alldata$schiz_bipolar_date) & !is.na(alldata$date_centre_0) & (alldata$schiz_bipolar_date <= alldata$date_centre_0)),]$schiz_bipolar <- 1

## History of corticosteroid use (prevalent at baseline visit)

# Read in my files of pre-prepared corticosteroid codes
system("dx download /#####/*")

# Identify all IDs with any corticosteroid use in HES data (and dates of first occurrence) - not GP as not all GP records available
# Note: No dates linked with ICD-9 codes, so these cannot be used
steroid_icd_codes <- read.csv("ICD10_corticosteroids.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")

steroid_icd_data <- first_occurence(ICD10 = unique(steroid_icd_codes$Code), GP = "", OPCS = "", cancer = "")
colnames(steroid_icd_data)[colnames(steroid_icd_data) == "date"] <- "steroid_date_HES"
alldata <- merge(alldata, unique(steroid_icd_data[names(steroid_icd_data) != "source"]), by.x = "Participant.ID", by.y = "eid", all.x = TRUE)

alldata <- ukb_dates(date_variable = "steroid_date_HES")

# Identify those who self-reported taking corticosteroids at baseline assessment centre visit
alldata$steroid_self <- 0

# Read in lists of self-reported corticosteroid medication codes
self_steroid_codes <- read.csv("Ritchie_20003_corticosteroids.csv", header = TRUE, stringsAsFactors = FALSE)

# Identify those who self-reported taking corticosteroid medication
index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) any(self_steroid_codes$Description %in% x)),]))
alldata$steroid_self[index] <- 1

# Assign IDs binary corticosteroid variable marker if corticosteroid use prior to baseline assessment centre
alldata$steroid <- 0
alldata[alldata$steroid_self == 1 |
          (!is.na(alldata$steroid_date_HES) & !is.na(alldata$date_centre_0) & (alldata$steroid_date_HES <= alldata$date_centre_0)),]$steroid <- 1

## History of statin use (prevalent at baseline visit)

# Read in my files of pre-prepared statin codes
system("dx download /#####/*")

# Identify those who self-reported taking statins at baseline assessment centre visit
alldata$statin_self <- 0

# Read in lists of self-reported statin medication codes
self_statin_codes <- read.csv("Ritchie_20003_statins.csv", header = TRUE, stringsAsFactors = FALSE)

# Identify those who self-reported taking statin medication
index <- which(sapply(medall0, FUN = function(x) "Cholesterol lowering medication" %in% x))
alldata$statin_self[index] <- 1

index <- which(sapply(medsub0, FUN = function(x) "Cholesterol lowering medication" %in% x))
alldata$statin_self[index] <- 1

index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) any(self_statin_codes$Description %in% x)),]))
alldata$statin_self[index] <- 1

# Assign IDs binary statin variable marker if statin use prior to baseline assessment centre
alldata$statin <- alldata$statin_self

## History of 2nd generation/atypical antipsychotics use (prevalent at baseline visit)

# Read in my files of pre-prepared 2nd generation antipsychotics codes
system("dx download /#####/*")

# Identify those who self-reported taking 2nd generation antipsychotics at baseline assessment centre visit
alldata$antipsychotic_self <- 0

# Read in lists of self-reported 2nd generation antipsychotic medication codes
self_antipsychotic_codes <- read.csv("Ritchie_20003_antipsychotics_2nd_gen.csv", header = TRUE, stringsAsFactors = FALSE)

# Identify those who self-reported taking 2nd generation antipsychotic medication
index <- as.numeric(rownames(trtmed0[apply(trtmed0, 1, function(x) any(self_antipsychotic_codes$Description %in% x)),]))
alldata$antipsychotic_self[index] <- 1

# Assign IDs binary 2nd generation antipsychotic variable marker if 2nd generation antipsychotic use prior to baseline assessment centre
alldata$antipsychotic <- alldata$antipsychotic_self

## Save the full complete dataframe with all columns in case need it again later
write.table(alldata, file = "G6PD_phenotype_data_FULL.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload G6PD_phenotype_data_FULL.txt")

### Keep only phenotype codes that will need in upcoming analyses ###
alldata <- alldata[c("Participant.ID", "Sex", "ethnicity", "ethnic_group", "sub_ethnic_group", "HbA1c", "Glucose", "BMI", "centre", "age", "date_centre_0",
                     "G6PD", "diabetes_loose", "pregnant",
                     "t2d_HES", "t2d_GP", "t2d_self", "t2d_date", "t2d_over35", "t2d_anyage", "t2d_age", "t2d_age_origin", "t2d_age_GP_self_min", "t2d_age_GP_self_origin", "t2d_date_GP_self_min",
                     "ret_HES", "DKD_HES", "neur_HES", "ret_OPCS", "ret_self", "DKD_self", "neur_self", "ret_HES_self", "DKD_HES_self", "neur_HES_self", "micro_HES", "micro_OPCS", "micro_self", "micro_HES_self",
                     "CV_death", "MI_HES", "stroke_HES", "MI_self", "stroke_self", "MI_HES_self", "stroke_HES_self",
                     "macro_HES", "macro_self", "macro_HES_self", "comps_HES", "comps_OPCS", "comps_self", "comps_HES_self",
                     "diabetes_strict_prev", "diabetes_strict_inc", "fam_hist_diab", "high_blood_pres",
                     "TDI", "smoke_status", "CVD", "gest_diabetes", "PCOS", "learn_disability", "schiz_bipolar", "steroid", "statin", "antipsychotic", "Fasting")]

### Save final phenotype dataframe for merging with genotypes ###
write.table(alldata, file = "G6PD_phenotype_data.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
system("dx upload G6PD_phenotype_data.txt")

