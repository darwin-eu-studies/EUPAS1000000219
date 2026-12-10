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

# start log ----
resultsFolder <- here("Results")
log_file <- paste0(here::here(resultsFolder), "/log.txt")
logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# create cdm ----
info(logger, "CREATE CDM OBJECT")
cdm <- cdmFromCon(
  con = db,
  cdmSchema = cdmSchema,
  writeSchema = writeSchema,
  cdmName = dbName, writePrefix = writePrefix
)


snap <- summariseOmopSnapshot(cdm)
snap |>
  omopgenerics::exportSummarisedResult(
    minCellCount = minCellCount,
    path = here::here("Results"),
    fileName = paste0("cdm_snap_", dbName, ".csv")
  )

# if sidiap or bifap, restrict to prescriptions -----
if (dbName == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}
if (dbName == "BIFAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}

# if germany, drop remove last 6 months ------
study_start<- as.Date("2010-01-01")
if(str_detect(tolower(cdmName(cdm)), "belgium|germany")){
max_end <- cdm$observation_period |> 
  summarise(max_obs = max(observation_period_end_date, na.rm = TRUE)) |> 
  pull()
study_end <- max_end - lubridate::days(180)
} else {
study_end <- NA
}

# instantiate study cohorts ------
source(here("instantiateCohorts.R"))
# estimate incidence ----
info(logger, "CALCULATE INCIDENCE")
inc_d_narrow <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_narrow",
  outcomeWashout = c(Inf, 365),
  outcomeTable = "cohort_adhd"
)
inc_d_broad <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_broad",
  outcomeWashout = c(Inf, 365),
  outcomeTable = "cohort_adhd"
)
inc_d_full <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_full",
  outcomeWashout = c(Inf, 365),
  outcomeTable = "cohort_adhd"
)
inc_all <- omopgenerics::bind(inc_d_narrow, inc_d_broad, inc_d_full)
inc_all |> 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                     path = resultsFolder,
                                     fileName =  paste0("inc_all_", dbName, ".csv"))

ids_req <- settings(cdm$indication_grped) %>%
  filter(
    !(cohort_name %in% c("Narcolepsy", "ADHD"))
  ) %>%
  pull("cohort_definition_id")

cdm$indication_2 <- subsetCohorts(cdm$indication_grped, ids_req, name = "indication_2")


inc_ind_narrow <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_narrow",
  outcomeWashout = Inf,
  outcomeTable = "indication_2"
)
inc_ind_broad <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_broad",
  outcomeWashout = Inf,
  outcomeTable = "indication_2"
)
inc_ind_full <- estimateIncidence(
  cdm,
  interval = c("months", "quarters", "years"),
  denominatorTable = "denominator_full",
  outcomeWashout = Inf,
  outcomeTable = "indication_2"
)
inc_ind <- omopgenerics::bind(inc_ind_narrow, inc_ind_broad, inc_ind_full)
inc_ind |> 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                       path = resultsFolder,
                                       fileName =  paste0("inc_ind_", dbName, ".csv"))

# estimate prevalence ----
info(logger, "CALCULATE PREVALENCE")
prev_narrow <- estimatePeriodPrevalence(
  cdm,
  interval = c("months", "years"),
  denominatorTable = "denominator_narrow",
  outcomeTable = "cohort_adhd"
)
prev_broad <- estimatePeriodPrevalence(
  cdm,
  interval = c("months", "years"),
  denominatorTable = "denominator_broad",
  outcomeTable = "cohort_adhd"
)
prev_full <- estimatePeriodPrevalence(
  cdm,
  interval = c("months", "years"),
  denominatorTable = "denominator_full",
  outcomeTable = "cohort_adhd"
)
prev_all <- omopgenerics::bind(prev_narrow, prev_broad, prev_full)
prev_all |> 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                       path = resultsFolder,
                                       fileName =  paste0("prev_all_", dbName, ".csv"))

# cohort attrition ----
cdm[["cohort_adhd_newuser"]] <- cdm[["cohort_adhd_newuser"]] |>
  addDemographics(
    age = TRUE,
    futureObservation = FALSE,
    priorObservation = FALSE,
    ageGroup = list(
      c(3, 11),
      c(12, 17),
      c(18, 24),
      c(25, 150)
    )
  ) |> 
  filter(!is.na(age),
         !is.na(sex),
         !is.na(age_group)) |>
  filter(age >= 3,
         age <= 150) |> 
  compute(temporary = FALSE, name = "cohort_adhd_newuser") |> 
  recordCohortAttrition("Missing age or sex or age below 3")

cohort_attrition <- summariseCohortAttrition(cdm[["cohort_adhd_newuser"]])
cohort_attrition |> 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                       path = resultsFolder,
                                       fileName =  paste0("attrition_", dbName, ".csv"))

# basline characteristics ----
info(logger, "GET NEW USER BASELINE CHARACTERISTICS")

char_res <- cdm[["cohort_adhd_newuser"]] |> 
  summariseCharacteristics(
    strata = list(c("age_group"), 
                  c("sex")),
    counts = TRUE, 
    demographics = TRUE,
    ageGroup = list(
      c(3, 11),
      c(12, 17),
      c(18, 24),
      c(25, 150)
    ),
    cohortIntersectFlag = list("Comorbidity" = list(
      targetCohortTable = "comorbidity",
      window = c(-Inf, 0)
    ),
    "Medications" = list(
      targetCohortTable = "medications",
      window = c(-Inf, 0)
    ))
  )
char_res |>
  omopgenerics::exportSummarisedResult(
    minCellCount = minCellCount,
    path = here::here("Results"),
    fileName = paste0("char_", dbName, ".csv")
  )

# summary of indications -----
info(logger, "GET NEW USER INDICATION CHARACTERISTICS")
cdm$cohort_adhd_add <- cdm[["cohort_adhd_newuser"]] %>%
  mutate(month = !!datepart("cohort_start_date", interval = "month"),
         year = !!datepart("cohort_start_date", interval = "year")) |>
  mutate(quarter = case_when(
    month %in% 1:3 ~ "quarter 1",
    month %in% 4:6 ~ "quarter 2",
    month %in% 7:9 ~ "quarter 3",
    month %in% 10:12 ~ "quarter 4",
    TRUE ~ NA
  ))  |> 
  compute(temporary = FALSE, name = "cohort_adhd_add")

indication_summary <- cdm$cohort_adhd_add |>
  summariseIndication(
                      strata = list(c("quarter"),c("age_group"),
                                    c("sex")), 
                      indicationCohortName = "indication_cohorts",
                      unknownIndicationTable = "condition_occurrence",
                      indicationWindow = list(
                                              c(-7, 0)
                                              )) %>% 
  filter(estimate_value != 0)


indication_summary |>
  omopgenerics::exportSummarisedResult(
    minCellCount = minCellCount,
    path = here::here("Results"),
    fileName = paste0("indication_", dbName, ".csv")
  )


indication_summary_grp <- cdm$cohort_adhd_add |>
  summariseIndication(
    strata = list(c("quarter", "year") ,
                  c("age_group", "year"),
                  c("age_group"),
                  c("sex") ), 
    indicationCohortName = "indication_grped",
    unknownIndicationTable = "condition_occurrence",
    indicationWindow = list(c(-90, 0),
                            c(-30, 0),
                            c(-7, 0),
                            c(0, 0),
                            c(-Inf, 0))) %>% 
  filter(estimate_value != 0)


indication_summary_grp |>
  omopgenerics::exportSummarisedResult(
    minCellCount = minCellCount,
    path = here::here("Results"),
    fileName = paste0("indication_grp_", dbName, ".csv")
  )


# summary of drug use -----
info(logger, "GET SUMMARY OF DRUG USE")

cdm$cohort_adhd_newuser_grp_ind <- cdm$cohort_adhd_add |>
  addCohortIntersectFlag(
    targetCohortTable = "indication_grped",
    window = list(
      c(0, 0),
      c(-30, 0),
      c(-7, 0),
      c(-90, 0)
    )
  )

dus_strata <- purrr::flatten(list(c("age_group", 
                      c("quarter"), 
                      c("sex"), 
                      cdm$cohort_adhd_newuser_grp_ind |>
                        select(ends_with(c("0_to_0", "m30_to_0",
                                           "m7_to_0", "m90_to_0"))) |> 
                        colnames())))

dose_res <- list()
strata_win <- c("0_to_0", "m30_to_0",
                "m7_to_0", "m90_to_0")
gaps <- c("30", "90")
for (i in 1:length(codelist)) {
for(j in 1:length(gaps)){
  working_codelist <- codelist[i]
  working_gap <- gaps[j]
  working_id <- settings(cdm$cohort_adhd_newuser) |> 
    filter(stringr::str_detect(cohort_name,
                               names(working_codelist))) |> 
    filter(stringr::str_detect(cohort_name,
                               working_gap)) |> 
    pull(cohort_definition_id)
  
  workingN <- nrow(cohortCount(cdm$cohort_adhd_newuser) |>
    filter(cohort_definition_id == working_id) |> 
    filter(number_records > 0))

  if(workingN > 0){
  cli::cli_inform("Getting drug use for {names(working_codelist)} with gap {working_gap}")
  dose_res[[paste0(i,"-",j)]] <- cdm$cohort_adhd_newuser_grp_ind  |>
    filter(cohort_definition_id == working_id) |> 
    summariseDrugUtilisation(ingredientConceptId = as.numeric(codelist[i]),
      strata = dus_strata)
  } else {
    cli::cli_inform("Skipping drug use for {names(working_codelist)} with gap {working_gap} - zero cohort count")
  }
  
}}

bind(dose_res) %>% 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
  path = resultsFolder,
  fileName = paste0(
    "dose_",
    dbName,
    ".csv"))

# summary of proportion of patients covered -----
info(logger, "GET SUMMARY OF PPC")
ppc <- cdm$cohort_adhd_add |> 
  summariseProportionOfPatientsCovered(strata = list(c("age_group", 
                                                       c("sex"))))
ppc %>% 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                       path = resultsFolder,
                                       fileName = paste0(
                                         "ppc_",
                                         dbName,
                                         ".csv"))

# summary of total treatment eras -----
info(logger, "GET SUMMARY OF TREATMENT ERAS AND TOTAL DURATION")

# add initial medication at index 
cdm$cohort_adhd_newuser_ever_add <- cdm$cohort_adhd_newuser_ever %>% 
  addCohortIntersectFlag(targetCohortTable = "cohort_adhd_30", window = c(0,0),nameStyle = "{cohort_name}")

med_columns <- cdm$cohort_adhd_newuser_ever_add |> 
  select(ends_with(c("_30_day_gap"))) |>  colnames()
med_names <- sub("_30_day_gap$", "", med_columns)

cdm$cohort_adhd_newuser_ever_add <- cdm$cohort_adhd_newuser_ever_add %>%
  mutate(initial_med = NA_character_)

for (i in seq_along(med_columns)) {
  col_name <- sym(med_columns[i])
  med_name <- med_names[i]
  
  cdm$cohort_adhd_newuser_ever_add <- cdm$cohort_adhd_newuser_ever_add %>% 
    mutate(initial_med = if_else(!!col_name == 1 & is.na(initial_med), med_name, initial_med))
}


cdm$cohort_adhd_newuser_ever_add <- cdm$cohort_adhd_newuser_ever_add %>% 
  select(-all_of(med_columns)) %>%
  mutate(year = !!datepart("cohort_start_date", interval = "year")) %>%
  mutate(month = !!datepart("cohort_start_date", interval = "month")) |>
  mutate(quarter = case_when(
    month %in% 1:3 ~ "quarter 1",
    month %in% 4:6 ~ "quarter 2",
    month %in% 7:9 ~ "quarter 3",
    month %in% 10:12 ~ "quarter 4",
    TRUE ~ NA
  )) |>
  addDemographics(
    age = FALSE,
    futureObservation = FALSE,
    priorObservation = FALSE,
    ageGroup = list(
      c(3, 11),
      c(12, 17),
      c(18, 24),
      c(25, 150)
    )
  )


total_eras_summary <- cdm$cohort_adhd_newuser_ever_add %>% 
  CohortCharacteristics::summariseCharacteristics(
    strata = list(c("age_group"), 
                  c("sex"),
                  c("quarter"),
                  c("year"),
                  c("initial_med")), 
    counts = TRUE, 
    demographics = FALSE,
    cohortIntersectCount = list(targetCohortTable = "cohort_adhd",
                                window = c(0, Inf)),
    cohortIntersectDays = list(targetCohortTable = "cohort_adhd", 
                               targetDate = "cohort_end_date",
                               window = c(0, Inf), 
                               order = "last"),
    conceptIntersectCount = list(conceptSet = adhd_code,
                                 window = c(0, Inf))
  )

total_eras_summary %>% 
  omopgenerics::exportSummarisedResult(minCellCount = minCellCount,
                                       path = resultsFolder,
                                       fileName = paste0(
                                         "total_eras_summary_",
                                         dbName,
                                         ".csv"))



# treatment patterns ----
info(logger, "GET TREATMENT PATTERNS - 30 day gap")
cdm <- bind(cdm$cohort_adhd_newuser_ever ,
            cdm$cohort_adhd_30, 
            name = "tp")
all_id  <- settings(cdm$tp) |>  
  filter(str_detect(cohort_name, "any_adhd_", negate = TRUE)) |> 
  pull(cohort_definition_id)
all_names  <- settings(cdm$tp) |> 
  filter(str_detect(cohort_name, "any_adhd_", negate = TRUE)) |> 
  pull(cohort_name)
index_id <- settings(cdm$tp) |> 
  filter(cohort_name == "any_adhd") |> 
  pull(cohort_definition_id)
event_id <- settings(cdm$tp) |> 
  filter(str_detect(cohort_name, "any_adhd", negate = TRUE)) |> 
  pull(cohort_definition_id)

cohorts <- data.frame(
  cohortId = all_id,
  cohortName = all_names,
  type = c("target", rep("event",length(event_id))))


# Compute pathways
pathways <- computePathways(
  cohorts = cohorts,
  cohortTableName = "tp",
  cdm = cdm,
  includeTreatments = "startDate",
  periodPriorToIndex = 0,
  minEraDuration = 0,
  eraCollapseSize = 30,
  combinationWindow = 28,  
  minPostCombinationDuration = 0,
  filterTreatments = "First",
  maxPathLength = 5
)

export(
  andromeda = pathways,
  outputPath = here("Results", "tp_30"),
  minCellCount = minCellCount
)

info(logger, "GET TREATMENT PATTERNS - 90 day gap")
cdm <- bind(cdm$cohort_adhd_newuser_ever,
            cdm$cohort_adhd_90, 
            name = "tp")
all_id  <- settings(cdm$tp) |>  
  filter(str_detect(cohort_name, "any_adhd_", negate = TRUE)) |> 
  pull(cohort_definition_id)
all_names  <- settings(cdm$tp) |> 
  filter(str_detect(cohort_name, "any_adhd_", negate = TRUE)) |> 
  pull(cohort_name)
index_id <- settings(cdm$tp) |> 
  filter(cohort_name == "any_adhd") |> 
  pull(cohort_definition_id)
event_id <- settings(cdm$tp) |> 
  filter(str_detect(cohort_name, "any_adhd", negate = TRUE)) |> 
  pull(cohort_definition_id)

cohorts <- data.frame(
  cohortId = all_id,
  cohortName = all_names,
  type = c("target", rep("event",length(event_id))))


# Compute pathways
pathways <- computePathways(
  cohorts = cohorts,
  cohortTableName = "tp",
  cdm = cdm,
  includeTreatments = "startDate",
  periodPriorToIndex = 0,
  minEraDuration = 0,
  eraCollapseSize = 90,
  combinationWindow = 28,  
  minPostCombinationDuration = 0,
  filterTreatments = "First",
  maxPathLength = 5
)

export(
  andromeda = pathways,
  outputPath = here("Results", "tp_90"),
  minCellCount = minCellCount
)


info(logger, 'ANALYSIS FINISHED')

# export results ----
info(logger, 'EXPORT RESULTS')
zip(
  zipfile = here(
  resultsFolder, paste0("results-", cdmName(cdm), ".zip")
), 
files = list.files(resultsFolder, recursive = TRUE, full.names = TRUE)
)
