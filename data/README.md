---
# **Datasets for the paper:** "*Parental age at reproduction accelerates offspring adult emergence with no apparent effects on reproductive success*"

This folder contains the data that was collected and analysed as part of a project investigating parental age effects 
on offspring life-history traits.

------------------------------------------------------------------------

Mark D. Pitt, Brendan O’Connor, Timothy D. Sheen, Davide M. Dominoni, Tom Tregenza, Jelle J. Boonekamp. **Parental age at reproduction accelerates offspring adult emergence with no apparent effects on reproductive success**. 
*bioRxiv*. [DOI:10.64898/2026.04.14.718189](https://www.biorxiv.org/content/10.64898/2026.04.14.718189v2.full)

------------------------------------------------------------------------

For any further information, please contact: Mark Pitt, email: [markdavidpitt\@gmail.com](mailto:markdavidpitt@gmail.com)

## Description of data:

The data from this project is contained in three seperate .RDS files. Additionally, the .xlsx file attached contains information on the pronotum widths, lengths, and weights of a subset of animals that had size measurements (for the script testing correlations between traits) recorded from the photographs.

------------------------------------------------------------------------

### RDS FILE 1: F1_filtered_data06022025.RDS

The spreadsheet contains life-history data from 1317 offspring from 78 parent pairs.

This RDS file contains all the necessary information to model the following offspring life-history traits:
early-life survival (i.e., first month survival), juvenile survival (i.e., survival from the first month to adulthood), 
total lifespan (i.e., survival from birth until death), development time (time between birth and adult emergence), adult lifespan (i.e., survival from adult emergence until death), 
and adult mass (in grams). This file was also used to create the data sheets required for the BaSTA analysis on the offspring's mortality parameters (see: ['000_ BaSTA_data_organisation.R'](https://github.com/MarkPitt99/Parental-age-and-pace-of-life/blob/main/scripts/000_BaSTA_data_organisation.R) in ['scripts'](https://github.com/MarkPitt99/Parental-age-and-pace-of-life/tree/main/scripts)).

All continuous predictors (i.e., *within_subject_age*, *avg.age* & *mothers_adult_mass*) were z-scaled prior to model specification (z-transformations took place in each trait script).

#### Key:

-   Column A: **F1_ID** - ID- *The unique identifier assigned to each individual offspring.*

-   Column B: **Include_in_total** - Y/N - *Flag dictates whether the offspring had complete lifespan data recorded.
  All offspring included had accurately recorded death dates.*
  
-   Column C: **Include_in_adult** - Y/N - *Dictates whether an individual offspring had accurately recorded adult emergence dates.
  If **N**, then the offspring could not be included in the analysis of any adult traits (i.e., adult mass, adult lifespan, development time, reproductive success). Eight F1 animals had unreliably recorded adult emergence dates, and were removed form the adult trait analyses.*

-   Column D: **Mother_ID** - ID - *The unique identifier assigned to each individual mother.*

-   Column E: **Father_ID** - ID - *The unique identifier given to each individual father.*

-   Column F: **PairID** - ID - *The combined unique identifier given to a pair of parents.
  All parents were mated with the same partner for the full duration of the study.*

-   Column G: **Temp** - Category - *The temperature treatment that parent pairs were moved to following their first mating attempt.
  Parents' were assigned to be maintained under one of the three following temperature treatments for the full duration of the study: 25.5°C, 28.0°C, or 30.5°C.*

-   Column H: **Timepoint** - numeric - *The numeric identifer given to each mating attempt.
  Parents had up to 8 mating attempts from which we collected and housed offspring to be included in the study.*

-   Column I: **age_at_mating** - numeric (weeks) - *The exact adult age of each individual offspring's mother at their time of conception (i.e., laying) (recorded in weeks).*

-   Column J: **avg.age** - numeric (weeks) - *The average age of the mother across all mating attempts resulting in succesfully hatched eggs (in weeks).
  A fixed measure of the mother's average age of reproduction that is shared and stable across all offspring in a family.*

-   Column K: **within_subject_age** - numeric (weeks) - *The mother's Δage at reproduction when the offspring was conceived, reflecting the parents actual age at mating (relative to their mean age).
  This value was calculated by taking the following: **age_at_mating - avg.age**.
  This value varies across offspring within individual families depending on the age of the mother at the time of laying.*

-   Column L: **cum_successful_matings** - numeric - *The number of succesful mating attempts (i.e., those matings that resulted in successfully hatched eggs) that the parent had undertaken when the individual offspring was conceived. This variable was included in an attempt to disentangle accumulated reproductive effort from Δage.*

-   Column M: **F1_hatch** - date (yyyy-mm-dd) - *The date that the individual offspring hatched.*

-   Column N: **F1_Adult_emergence** - date(yyyy-mm-dd) - *The date that the individual offspring reached adulthood.
  Given a value of **NA** if the offspring failed to reach adulthood.
  Eight offspring reached adulthood but had highly uncertain adult emergence dates, so were given an N in the Include_in_adult flag column, and excluded from the analysis of adult traits.*

-   Column O: **F1_sex** - M/F - *The sex of the individual offspring. Either Male (M), Female (F), or NA if the offspring died before adulthood.*

-   Column P: **F1_death_date** - date(yyyy-mm-dd)- *The date when the individual offspring was observed dead.* 

-   Column Q: **F1_adultmass** - grams - *The weight of the offspring (in grams), measured at least 24 hours after we first observed adult emegrence. 
  Given a value of NA if the offspring died before reaching adulthood.*

-   Column R: **adult_surv** - 1/0 - *The flag indicating if an individual offspring survived to adulthood.
  1 = the offspring succesfully reached adulthood. 0 = the offspring died before adulthood.*

-   Column S: **total_lifespan** - numeric (in weeks) - *The total lifespan of the offspring (i.e., the difference between the death date and hatch date).*

-   Column T: **development_time** - numeric (in weeks) - *The time taken for the offspring to reach adulthood (i.e., the difference between the hatch date and adult emergence date).
  Given a value of NA if the offspring did not reach adulthood.*

-   Column U: **adult_lifespan** - numeric (in weeks) - *The total time spent as an adult/total time spent having reached reproductive maturity (i.e, the difference between the adult emergence date and the death date).
  Given a value of NA if the offspring did not reach adulthood.*

-   Column V: **Mother_bodymass** - numeric (in grams) - *The adult weight of the offspring's mother (measured 24 hours after the mothers own adult emergence date).
  This variable was included in the analysis of offspring adult mass.*

-   Column W: **Father_bodymass** - numeric (in grams) - *The adult weight of the offspring's father (as measured 24 hours after the fathers own adult emergence date).*

-   Column X: **Maternal_grandfather_ID** - ID - *The unique identifier given to the offsprings maternal grandfather.*

-   Column Y: **Maternal_grandmother_ID** - ID - *The unique identifier given to the offsprings maternal grandmother.*

-   Column Z: **Paternal_grandmother_ID** - ID - *The unique identifier given to the offsprings paternal grandfather.*

-   Column BA: **Paternal_grandfather_ID** - ID - *The unique identifier given to the offsprings paternal grandmother.*

-   Column BB: **mothers_age_at_entry** - numeric  (in weeks) - *The exact age of the mother at the **first** mating attempt (i.e., timepoint 1).*

-   Column BC: **succesful_mate_count** - numeric- *The total number of matings that the offspring's parents succesfully undertook over their full life course (i.e., the total number of matings resulting in succesfully hatched eggs).*

------------------------------------------------------------------------

### RDS FILE 2: F1_Fecundity_16092025.RDS

This RDS file includes data on the subset of offspring that were succesfully mated at adulthood, which was used to assess how increasing parental age affected offspring reproductive success. This data was used in the analyses on offspring fecundity and hatching success.

This spreadhseet contains informatiomn on the reproductive success of 83 offspring descending from 45 parent pairs. 

#### Key:

-   Column A: **F1_ID** - ID- *The unique identifier assigned to each individual offspring.*

-   Column B: **mating_date** - date (yyyy-mm-dd) - *The date that the mating attempt for the individual offspring was undertaken.*

-   Column C: **Totaleggcount** - numeric- *The total number of eggs laid by the offspring.*

-   Column D: **Totalhatchcount** - numeric - *The total number of eggs that were hatched by the individual offspring.*

-   Column E: **Include_in_total** - Y/N - *Flag dictates whether the offspring had complete lifespan data recorded.
  All offspring included had accurately recorded death dates.*

- Column F: **Temp** - Category - *The temperature treatment that parent pairs were moved to following their first mating attempt.
  Parents' were assigned to be maintained under one of the three following temperature treatments for the full duration of the study: 25.5°C, 28.0°C, or 30.5°C.*

-   Column G: **Timepoint** - numeric - *The numeric identifer given to each of the parents mating attempts.
  We only mated offspring descending from either timepoints 1&2 (later classed as descending from young parents) or from timepoints 5 - 8 (later classed as descending from old parents).*

-   Column H: **F0_timepoint_binned** - category- *A grouping variable that broadly classes offspring from descending either "early" or "late" from within their parents life. "Early" offspring descend from timepoints 1&2, while "late" offspring descend from timepoints 5-8.*

-   Column I: **F1_hatch** - date (yyyy-mm-dd) - *The date that the individual offspring hatched.*

-   Column J: **F1_Adult_emergence** - date(yyyy-mm-dd) - *The date that the individual offspring reached adulthood.*
  
-   Column K: **F1_death_date** - date(yyyy-mm-dd)- *The date when the individual offspring was observed dead.*

-   Column L: **F1_adultmass** - grams - *The weight of the offspring (in grams), measured at least 24 hours after we first observed adult emergence.*
  
-   Column M: **PairID** - ID - *The combined unique identifier given to a pair of parents.
  All parents were mated with the same partner for the full duration of the study.*

-   Column N: **Maternal_grandfather_ID** - ID - *The unique identifier given to the offsprings maternal grandfather.*

-   Column O: **Maternal_grandmother_ID** - ID - *The unique identifier given to the offsprings maternal grandmother.*

-   Column P: **Paternal_grandmother_ID** - ID - *The unique identifier given to the offsprings paternal grandfather.*

-   Column Q: **Paternal_grandfather_ID** - ID - *The unique identifier given to the offsprings paternal grandmother.*

------------------------------------------------------------------------

### RDS FILE 3: F0_final_data_08012026.RDS

This RDS file includes the information on the survival and removal times of individual parent animals from the study. This data was used in an exploratory analysis looking at the impact of the temperature treatments on the parents survival. Since parent animals were removed from the study from either reproductive senescence or death, it was difficult to create models that explcilty tested whether temperature affected parent longevity. Hence, this data was used more for a visual assesment on how temperature treatments affected parental survival.

Includes information on the survival and removal times of all 156 parent animals (that form the 78 parent pairs).

#### Key:

-   Column A: **Cricket_ID** - ID - *The unique identifier assigned to each parent animal.*

-   Column B: **mateID** - ID- *The unique identifier given to the partner of the individual parent animal.*

-   Column C: **PairID** - ID - *The unique identifier given to the pair of parent animals.*

-   Column D: **Hatch_Date** - date (yyyy-mm-dd) - *The date that the parent animal hatched.*

-   Column E: **Adult_date** - date(yyyy-mm-dd) - *The date that the parent animal reached adulthood.*

-   Column F: **death_date** -date(yyyy-mm-dd) - *The observed date of death for the parent animal.*

-   Column G: **Temperature_treatment** - Category- *The temperature treatment that parent pairs were moved to following their first mating attempt.
  Parents' were assigned to be maintained under one of the three following temperature treatments for the full duration of the study: 25.5°C, 28.0°C, or 30.5°C.*

-   Column H: **Mass** - numeric (grams) - *The mass of the parent animal as measured 24 hours after adult emergence.*

-   Column I: **Mother_ID** - ID - *The unique identifer given to the mother of the parent animal.*
 
-   Column J: **Father_ID** - ID - *The unique identifer given to the father of the parent animal.*

-   Column K: **Sex** - M/F - *The sex of the parent animal. Either Male (M) or Female (F).*

-   Column L: **climate_date** - date(yyyy-mm-dd) - *The date that the parent animal was moved from their temperature treatment to the climate room (with a set temperature of 28.5 celsius), which occured either due to reproductive cessation (where the parent animal no longer produced viable eggs) or due to the end of the study period (> timepoint 8). Animals that died during the experimental period were given a value of NA.*

-   Column M: **Parents_First_mating_date** - date (yyyy-mm-dd) - *The date of the parents first mating attempt.*

-   Column N: **age_at_first_mating**  - numeric  (in weeks) - *The exact age of the parent animal at their **first** mating attempt (i.e., timepoint 1).*

-   Column O: **time_in_incubator** - numeric (in weeks) - *The total duration each animal spent in the incubator before being moved to the climate room. Individuals are given a value of NA if they died within the experimental period at their set temperature treatment.*

-   Column P: **lifespan** - numeric (in weeks) - *The total time between entering their experimental temperature treatment and their death date (i.e, the difference between the parents first mating date and their death date).*

-   Column Q: **Removal_date** - date(yyyy-mm-dd) - *This column combines the dates for animals that were removed to the climate room and those that were removed due to dying within the experimental period. This column combines all removals into one variable, irrespective of ehether that removal was from an observed death or artificially (from reproductive cessation).*

-   Column R: **event** - 1/0 - *A censoring flag that indicates whether an animal was observed dying within the experimental period or was removed to the climate room. 1 = Animal moved to the climate room. 0 = Animal died within the incubator and did not spend any time in the climate room.*

-   Column S: **time_in_study** - numeric (weeks) - *The total duration of time that a parent animal spent within the study before either dying or being experimentally removed. Calculated as the difference between the first mating date and the removal date.*

------------------------------------------------------------------------

### RDS FILE 4: F0_egglengthdata.RDS

This RDS file includes information on the size of the eggs laid by the parents, alongside some additional details on the development of these eggs, as well as the number of hatched offspring and fecundity of this generation. This data was used to describe how an advanced parental age affected both the size (length; in mm), and variability, of the eggs laid on both the day of laying (day 0) and five days into incubation (day five; where egg size is believed to peak in size). Also includes additional information on the F0 parents that isn't relevant for this analysis. 

#### Key:

-   Column A: **female_id** - ID- *The unique identifier assigned to each individual mother (i.e., the mother in the experimental F0 pair that formed the parental generation).*

-   Column B: **timepoint** - numeric - *The numeric identifer given to each mating attempt.
  Mothers had up to 8 mating attempts from which we collected and housed offspring to be included in the study.*

-   Column C: **d5_eye_distance** - numeric - *Not included in our analysis. A measure of the development of the offspring. For each egg on day 5, the distance of the eyespot to the anterior pole of the egg was measured (in mm; this was later divided by the total length of the egg to give an eyespot/length ratio, which was thought to provide a continous measure of developmental progress.*

-   Column D: **eyespot_ratio** - numeric - *Not included in our analysis. A measure of the development of the offspring. The developmental ratio for the egg five days into development. This measure reflects the d5_eye_distance divided by the total length of the egg to give the eyespot/length ratio, which was thought to give a continous measure of developmental progress. Values of this measure should only be looked at on day five, since the same egg was not measured on both day 0 and day 5.*

-   Column F: **day** - category - *The day at which the egg was measured. Eggs were measured (in mm) using the line measurement tool in ImageJ. Day was included as a fixed effect within our models.*

-   Column G: **egg_length** - numeric - *The length of the egg (in mm). Five eggs were randomly selected to be measured from each batch of eggs on either day 0 or day 5. This is the response of our egg length models.*

 -   Column H: **avg.age** - numeric (weeks) - *The average age of the mother across all mating attempts resulting in succesfully laid eggs (in weeks; notice that this is slightly different to the way in which average age was calculated for the offspring generation).
  A fixed measure of the mother's average age of reproduction that is shared and stable across all offspring in a family. Used as a measure of any quality effects.*

 -   Column I: **male_id** - ID - *The Identity of the male in the pair in which the female was mated with throughout their full duration in the study.*

 -   Column J: **PairID** - ID - *The unique identifier given to the pair of parent animals.*

 -   Column K: **hatch_date** -  date(yyyy-mm-dd) - *The date that the F0 mother hatched.*

 -   Column L: **death_date** -  date(yyyy-mm-dd) - *The date that the F0 mother died.*

-   Column M: **temperature** - Category - *The temperature treatment that parent pairs were moved to following their first mating attempt.
  Parents' were assigned to be maintained under one of the three following temperature treatments for the full duration of the study: 25.5°C, 28.0°C, or 30.5°C.*

-   Column N: **female_mass** - numeric (g) - *The weight of the F0 mother (in grams).*

-   Column O: **male_mass** - numeric (g) - *The weight of the F0 father (in grams).*

-   Column P: **age_at_mating** - numeric  (in weeks) - *The exact age of the mother at each mating attempt.*

-   Column Q: **age_at_mating** - numeric  (in weeks) - *The exact age of the mother at each mating attempt.*

-   Column R: **Mother_ID** - ID - *The identity of the colony mother for this experimental individual.*

-   Column S: **Father_ID** - ID - *The identity of the colony father for this experimental individual.*

-   Column T & U: **remove_time & death_time** - *used for inspecting data, not included in any analysis*

-   Column V:  **egg_count_b1** - numeric (count)- *The number of eggs laid in the first batch of eggs produced by the parent pair*

-   Column W:  **egg_count_b3** - numeric (count)- *The number of eggs laid in the third batch of eggs produced by the parent pair*

-   Column X:  **egg_count** - numeric (count)- *The total number of eggs laid by each parent pair at the given timepoint*

-   Column Y - BA:  **length_d0, length_d5, development** - numeric (count)- *old columns that are still present in this data frame. These are captured by the "length" column in this pivoted dataset. Columns should have been removed.*

-  Column Y - BB:  **nymph_count** - numeric (count) - *The number of F1 offspring hatched in the first batch of eggs laid by the F0 parent pairs.*

-  Column BC: **egg_counts** - numeric (count) - duplicated from "egg count".

-  Column BD: **delta_age** - numeric (weeks) - *The mother's Δage at reproduction when the eggs were laid, reflecting the parents actual age at mating (relative to their mean age).
  This value was calculated by taking the following: **age_at_mating - avg.age**.
  This value varies across egg measurements within individual females depending on the age of the mother at the time of laying.*

-  Column BE: **avg.age_scaled** - numeric (SD) - *The Z-scaled average age measurement. Included in all models as a fixed effect.*

-  Column BF: **mothers_bodymass-scaled** - numeric (SD) - *The Z-scaled maternal mass measurement. Included in all models as a fixed effect.*

-  Column BG -bh: **delta_age_scaled & delta.age** - numeric (SD) - *The Z-scaled within-subject age measurement (duplicated accidentally into two columns with the same values). Delta.age included in all models as a fixed effect.*
