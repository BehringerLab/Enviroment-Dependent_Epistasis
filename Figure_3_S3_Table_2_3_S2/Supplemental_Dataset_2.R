library(dplyr)
library(emmeans)


###Supplemental Dataset 2

#setwd("<Path to>/GitHub/Figure_3_S3_Table_2_3_S2")

AB_Mutants<- read.table("Mutants_10_day_AMR.txt",sep="\t",header=TRUE)
AB_Mutants


# Make sure these are factors
AB_Mutants$Clone <- factor(AB_Mutants$Clone)
AB_Mutants$Drug <- factor(AB_Mutants$Drug)

reconstruction_analysis <- function(data, drug_name) {
  
  # Select one antibiotic
  dat <- data %>%
    filter(Drug == drug_name)
  
  # Treat each strain as a fixed group
  dat$Clone <- factor(
    dat$Clone,
    levels = c(
      "Ancestor",
      "ompF",
      "AcrB",
      "AcrB/OmpF",
      "408-FR-A",
      "408-FR-B",
      "403-FR-A",
      "403-FR-B"
    )
  )
  # Model strain means
  model <- lm(Difference ~ Clone, data = dat)
  
  # Estimated marginal means
  emm <- emmeans(model, ~ Clone)
  
  # Matched reconstruction contrasts
  contrasts <- contrast(
    emm,
    adjust="sidak",
    method = list(
      
      # Known mutation effects
      "AcrB - Ancestor" =
        c(-1, 0, 1, 0, 0, 0, 0, 0),
      
      "AcrB/OmpF - Ancestor" =
        c(-1, 0, 0, 1, 0, 0, 0, 0),
      
      # Additional evolved effects
      "408-FR-A - AcrB" =
        c(0, 0, -1, 0, 1, 0, 0, 0),
      
      "408-FR-B - AcrB" =
        c(0, 0, -1, 0, 0, 1, 0, 0),
      
      "403-FR-A - AcrB/OmpF" =
        c(0, 0, 0, -1, 0, 0, 1, 0),
      
      "403-FR-B - AcrB/OmpF" =
        c(0, 0, 0, -1, 0, 0, 0, 1)
    ),
    infer = c(TRUE, TRUE)
  )
  
  # Convert to data frame
  results <- as.data.frame(contrasts)
  
  results$Drug <- drug_name
  
  results
}

all_reconstruction_results <- bind_rows(
  reconstruction_analysis(AB_Mutants, "ERY"),
  reconstruction_analysis(AB_Mutants, "NAL"),
  reconstruction_analysis(AB_Mutants, "PEN"),
  reconstruction_analysis(AB_Mutants, "STR"),
  reconstruction_analysis(AB_Mutants, "TET"),
  reconstruction_analysis(AB_Mutants, "TMS")
)

all_reconstruction_results
