library(CATALYST)
library(SingleCellExperiment)
library(qs2)
library(dplyr)

sce <- qs2::qs_read("data/SCEforCarina.qs2")

unique(cluster_ids(sce))
cluster_codes(sce)
colData(sce)
rowData(sce)
table(sce$patient_id,sce$condition,sce$Trial)

# NB: There may be some patients with clinical data that did not provide sample for mass cytometry
eln_breaks <- list(
  M03 = c(-Inf, 10,       Inf),   # <=10 Fav; >10 Warning (Unfavorable if confirmed)
  M06 = c(-Inf, 1,   10,  Inf),   # <=1 Fav; >1-10 Warning; >10 Unfavorable
  M12 = c(-Inf, 0.1, 1,   Inf)    # <=0.1 Fav; >0.1-1 Warning; >1 Unfavorable
)

eln_labels <- list(
  M03 = c("Favorable", "Warning"),
  M06 = c("Favorable", "Warning", "Unfavorable"),
  M12 = c("Favorable", "Warning", "Unfavorable")
)

# M09 is NOT an ELN milestone; use M12
eln_breaks$M09 <- eln_breaks$M12  
eln_labels$M09 <- eln_labels$M12

classify_eln <- function(value, col)
  cut(value, breaks = eln_breaks[[col]], labels = eln_labels[[col]], right = TRUE)


#Clinical data N007:
clindf <- read_delim("N007 Clinical Data cleaned_2023_fin2.csv", delim = ";", escape_double = FALSE, trim_ws = TRUE) %>% 
  select(c(patient, M3BCR.ABL.IS., M6BCR.ABL.IS., M9BCR.ABL.IS.,M12BCR.ABL.IS.)) # Clinical data
colnames(clindf) <- c("patient", "M03", "M06", "M09","M12")

clindf <- clindf %>%
  mutate(
    ELN_M03 = classify_eln(M03, "M03"),
    ELN_M06 = classify_eln(M06, "M06"),
    ELN_M09 = classify_eln(M09, "M09"),
    ELN_M12 = classify_eln(M12, "M12")
  )
write_csv2(clindf %>% select(patient,ELN_M03,ELN_M06,ELN_M09,ELN_M12), file="DataExport/BCRABL1IS_N007.csv")

#Clinical data ENEST1st:
key <-read.csv2("~/Dropbox/Rstudio/FinalCML2024/ENESTMeta 2025.csv") %>% select(enestID, patient_id) %>% distinct()
key$patient_id <- as.numeric(key$patient_id)
colnames(key) <- c("PID", "patient")

PCR <- read_delim("~/Dropbox/Rstudio/Nilotinib in Serum and signaling/PCR MAY 2024_EDIT_long_average_import.csv",
                      delim = ";", escape_double = FALSE, trim_ws = TRUE)[,-1] %>% select(c("PID", "M03","M06","M09","M12"))
PCR <- inner_join(PCR, key[1:52,], by = "PID") %>% select(-PID)

classify_eln <- function(value, col)
  cut(value, breaks = eln_breaks[[col]], labels = eln_labels[[col]], right = TRUE)

PCR <- PCR %>%
  mutate(
    ELN_M03 = classify_eln(M03, "M03"),
    ELN_M06 = classify_eln(M06, "M06"),
    ELN_M09 = classify_eln(M09, "M09"),
    ELN_M12 = classify_eln(M12, "M12")
  )
write_csv2(PCR %>% select(patient,ELN_M03,ELN_M06,ELN_M09,ELN_M12), file="DataExport/BCRABL1IS_ENEST.csv")
