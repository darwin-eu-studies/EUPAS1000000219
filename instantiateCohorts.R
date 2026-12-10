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

# denominator cohort  -----
info(logger, "CREATE DENOMINATOR COHORT FOR INCIDENCE AND PREVALENCE")
cdm <- generateDenominatorCohortSet(
  cdm,
  name = "denominator_narrow",
  cohortDateRange = as.Date(c(study_start, study_end)), 
  ageGroup = list(
    c(3, 11),
    c(12, 17),
    c(18, 24),
    c(25, 150)
  ),
  sex = c("Both", "Male", "Female"),
  daysPriorObservation = 365,
  requirementInteractions = TRUE
)
cdm <- generateDenominatorCohortSet(
  cdm,
  name = "denominator_broad",
  cohortDateRange = as.Date(c(study_start, study_end)), 
  ageGroup = list(
    c(3, 17),
    c(18, 150)
  ),
  sex = c("Both", "Male", "Female"),
  daysPriorObservation = 365,
  requirementInteractions = TRUE
)
cdm <- generateDenominatorCohortSet(
  cdm,
  name = "denominator_full",
  cohortDateRange = as.Date(c(study_start, study_end)), 
  ageGroup = list(
    c(3, 150)
  ),
  sex = c("Both", "Male", "Female"),
  daysPriorObservation = 365,
  requirementInteractions = TRUE
)


# adhd drug codes  ----
codelist <- c(
  "methylphenidate" = 705944,
  "dextroamphetamine" = 719311, 
  "lisdexamfetamine" = 709567,
  "atomoxetine" = 742185,
  "guanfacine" = 1344965
)

adhd_code <- getDrugIngredientCodes(cdm,
                                    name = names(codelist),
                                    ingredientRange = c(1, Inf)) 
names(adhd_code) <- str_remove_all(names(adhd_code), "[\\d_]")

adhd_code <- c(adhd_code,
              list("any_adhd_med" = unique(purrr::flatten_int(adhd_code))))


# adhd cohorts ----
info(logger, "CREATE ADHD COHORT OUTCOME COHORT")
# will be used for incidence and prevalence outcome
adhd_code_30 <- adhd_code
names(adhd_code_30) <- paste0(names(adhd_code_30), "_30_day_gap")
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = "cohort_adhd_30",
  conceptSet = adhd_code_30,
  gapEra = 30 
) 

adhd_code_90 <- adhd_code
names(adhd_code_90) <- paste0(names(adhd_code_90), "_90_day_gap")
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = "cohort_adhd_90",
  conceptSet = adhd_code_90,
  gapEra = 90 
) 
cdm <- bind(cdm$cohort_adhd_30,
            cdm$cohort_adhd_90,
            name = "cohort_adhd")

cdm$cohort_adhd <- cdm$cohort_adhd |> 
  filter(cohort_end_date > cohort_start_date) |>  # require at least one day
  recordCohortAttrition("Requrie cohort end date is next date or later") |> 
  compute(temporary = FALSE, name = "cohort_adhd")

info(logger, "CREATE ADHD NEW USER COHORTS")
# will be used for drug utilisation summary
cdm$cohort_adhd_newuser <- cdm$cohort_adhd |> 
  DrugUtilisation::requireObservationBeforeDrug(days = 365, 
                                                name = "cohort_adhd_newuser") |>  
  DrugUtilisation::requirePriorDrugWashout(days = 365, 
                                           name = "cohort_adhd_newuser") |>
  DrugUtilisation::requireDrugInDateRange(as.Date(c(study_start, study_end)), 
                                           name = "cohort_adhd_newuser")  

info(logger, "CREATE ANY ADHD DRUG COHORT")
# split for 30 day gap versus 90 day gap
id_30 <- settings(cdm$cohort_adhd) |> 
  filter(cohort_name %in% names(adhd_code_30)) |> 
  pull("cohort_definition_id")
cdm$cohort_any_adhd_30 <- cdm$cohort_adhd |>
  unionCohorts(name = "cohort_any_adhd_30",
               cohortName = "any_adhd_medication_30_day_gap", 
               cohortId = id_30)

id_90 <- settings(cdm$cohort_adhd) |> 
  filter(cohort_name %in% names(adhd_code_90)) |> 
  pull("cohort_definition_id")
cdm$cohort_any_adhd_90 <- cdm$cohort_adhd |>
  unionCohorts(name = "cohort_any_adhd_90",
               cohortName = "any_adhd_medication_90_day_gap", 
               cohortId = id_90)

# ANY adhd drug new user cohorts 
# will be used for obj 5. summary of prescription and obj.6 treatment patterns 
adhd_code_all <- unlist(adhd_code)
adhd_code_all <- unname(adhd_code_all)
adhd_code_all <- list("any_adhd" = adhd_code_all)

cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = "cohort_adhd_any",
  conceptSet = adhd_code_all,
  gapEra = 99999
) 


cdm$cohort_adhd_newuser_ever <- cdm$cohort_adhd_any |> 
  DrugUtilisation::requireObservationBeforeDrug(days = 365, 
                                                name = "cohort_adhd_newuser_ever") |>  
  DrugUtilisation::requireDrugInDateRange(as.Date(c(study_start, study_end)), 
                                          name = "cohort_adhd_newuser_ever")  |> 
  DrugUtilisation::requireIsFirstDrugEntry(name = "cohort_adhd_newuser_ever")


# indication cohorts -----
info(logger, "INSTANTIATE INDICATION COHORTS")
path_to_indication <- here("Indication/ADHD_codelist_FINAL.csv")
cohort_details <- read_csv(path_to_indication,
                           col_types = cols(.default = col_guess(), 
                                            condition = col_character(),
                                            name = col_character(),
                                            domain = col_character(),
                                            vocabulary = col_character(),
                                            concept_id = col_integer()))

indication_concept <- split(cohort_details$concept_id, 
                            cohort_details$condition)
indication_concept <- omopgenerics::newCodelist(indication_concept)

cdm <- CDMConnector::generateConceptCohortSet(
  cdm = cdm,
  conceptSet = indication_concept,
  name = "indication_cohorts",
  limit = "all", 
  end = 0 
)   

indication_grped <- list(
  "narcolepsy" = indication_concept$narcolepsy,
  "adhd" = indication_concept$adhd,
  "off_label" = as.vector(unlist(indication_concept[!names(indication_concept) %in% c(
    "narcolepsy",
    "adhd"
  )]))
)
indication_grped <- omopgenerics::newCodelist(indication_grped)

cdm <- CDMConnector::generateConceptCohortSet(
  cdm = cdm,
  conceptSet = indication_grped,
  name = "indication_grped",
  limit = "all" , 
  end  = 0
)   



info(logger, "INSTANTIATE COHORTS FOR CHARACTERISATION")
comorbidity_cs <- CodelistGenerator::codesFromConceptSet(path = here("comorbidity"),
                                                         cdm = cdm)

cdm <- CDMConnector::generateConceptCohortSet(cdm = cdm,
                                              name = "comorbidity_common",
                                              conceptSet = comorbidity_cs,
                                              limit = "first",
                                              overwrite = TRUE)


cdm <- CDMConnector::generateConceptCohortSet(
  cdm = cdm,
  conceptSet = indication_concept,
  name = "indication_comm",
  limit = "first" , 
)   

cdm <- omopgenerics::bind(cdm$comorbidity_common, cdm$indication_comm, name = "comorbidity")

medication_cs <- CodelistGenerator::codesFromConceptSet(path = here("medications"),
                                                        cdm = cdm)
cdm <- CDMConnector::generateConceptCohortSet(cdm = cdm,
                                              name = "medications",
                                              conceptSet = medication_cs,
                                              limit = "first",
                                              overwrite = TRUE)

