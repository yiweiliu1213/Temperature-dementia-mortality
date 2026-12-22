###### Packages ----
library(data.table)
library(dlnm)
library(survival)
library(splines)
library(MASS)
setDTthreads(2L)

###### Paths ----
data_dir <- "data"
output_dir <- "results"
mortality_file <- file.path(data_dir, "data_dementia.rds")
if (!file.exists(mortality_file)) stop("Matched records are required. See README.md.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

###### Study area and projection calendar ----
n_counties <- 95L
calendar <- seq(as.Date("2010-01-01"), as.Date("2100-12-31"), by = "day")
calendar <- calendar[format(calendar, "%m-%d") != "02-29"]

###### Main analyses ----
source("01_Exposure_Response_Models.R", local = new.env())
source("02_Baseline_Burden.R", local = new.env())
source("03_Future_Projection.R", local = new.env())
source("04_Driver_Decomposition.R", local = new.env())
source("05_Adaptation_Analysis.R", local = new.env())
source("06_Population_Pathway_Analysis.R", local = new.env())
