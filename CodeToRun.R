# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open source dependencies.

# Please restore the renv file first ----
# if you have not installed renv, please first install: install.packages("renv")
renv::activate()
renv::restore()

# Load required packages ----
library(DBI)
library(dplyr)
library(log4r)
library(CDMConnector)
library(here)
library(IncidencePrevalence)
library(RPostgres)
library(DrugUtilisation)
library(CodelistGenerator)
library(readr)
library(omopgenerics)
library(CohortConstructor)
library(CohortCharacteristics)
library(PatientProfiles)
library(TreatmentPatterns)
library(stringr)
library(SqlRender)
library(OmopSketch)

# database name ----
dbName <- "..."

# database connection ----
db <- dbConnect(...)

# The name of the schema that contains the OMOP CDM with patient-level data
cdmSchema <- "..."

# The name of the schema where results tables will be created 
writeSchema <- "..."

# Table prefix -----
writePrefix <- "..."

# Minimum counts ----
# minimum counts that can be displayed according to data governance
minCellCount <- 5


# Run the study code ----
source(here("RunStudy.R"))
