# William's code for data loading and combining functions, modified to save in wide format
load_data <- function() {
  # nulisa_aq, logical indicating if the NULISA data should use absolute concentrations or NPQ values
  
  #Olink data, two files for different blocks
  Olink_data_raw1 <- read_parquet(here('..', '..', 'Data', 'OlinkHT', "VL-3530B6_1-7_NPX_2025-06-13.parquet"))
  Olink_data_raw2 <- read_parquet(here('..', '..', 'Data', 'OlinkHT', "VL-3530B6_b8_NPX_2025-08-20.parquet")) %>%
    mutate(NPX = PCNormalizedNPX)
  Olink_data_raw <- bind_rows(Olink_data_raw1, Olink_data_raw2) %>%
    filter(!str_detect(Assay, "Extension\\u00A0control\\u00A01|Amplification\\u00A0control\\u00A01|Incubation\\u00A0control\\u00A01|Extension\\u00A0control\\u00A02|Amplification\\u00A0control\\u00A02|Incubation\\u00A0control\\u00A02")) %>%
    filter(!grepl("Extension|Amplification|Incubation", Assay)) %>%
    # Remove APOE due to QC warnings
    filter(Assay != "APOE")
  
  
  Olink_data_processed <- Olink_data_raw %>%
    filter(str_detect(SampleID, "Plasma|DBS")) %>% 
    mutate(Replicate = str_detect(SampleID, "[a-z]$")) %>%
    separate(SampleID, into = c("SampleType", "Sample"), sep = "-",  remove = FALSE, extra= "drop") %>%
    mutate(Sample = as.numeric(Sample),
           Method = 'PEA',
           Block = paste0("PEA_HT", Block)) 
  
  
  Olink_data_sel <- Olink_data_processed %>%
    select(c(SampleID, SampleType, Sample, WellID, DataAnalysisRefID, UniProt, Assay, NPX, Replicate, Method, Block)) %>%
    rename(Samples = SampleID, 
           SampleID = Sample, 
           Concentration = NPX, 
           Protein = Assay,
           Panel = Block
    ) 
  
  #Add LOD
  Olink_LOD <- read_delim( here('..', '..', 'Processed_data', "Explore HT_Fixed LOD.csv"), delim= ";", show_col_types = FALSE)
  
  Olink_data_LOD <- Olink_data_sel %>% left_join(Olink_LOD %>% select(-c(AssayType, Panel, Block )), 
                                                 by = c('Protein' = 'Assay', 'UniProt' = 'UniProt',  'DataAnalysisRefID' = 'DataAnalysisRefID'))
  
  Olink_data <- Olink_data_LOD %>%
    rename(LOD = LODNPX) %>%
    select(Samples, SampleType, UniProt, SampleID, 
           Protein, Concentration, Panel, Replicate, Method, LOD ) 
  
  #Calculate per sample type detectability
  Olink_data_det <- Olink_data %>%
    group_by(Protein, SampleType) %>%
    summarise(
      Detectability = mean(Concentration >= LOD, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    mutate(SampleType = paste0("Detectability_", SampleType)) %>%
    pivot_wider(
      names_from  = SampleType,
      values_from = Detectability
    )
  
  # Add back to original df by Protein
  Olink_data_tot <- Olink_data %>%
    group_by(Protein) %>%
    mutate(Detectability = mean(Concentration >= LOD, na.rm = TRUE) * 100) %>%
    ungroup() %>%
    left_join(Olink_data_det, by = "Protein") %>%
    mutate(
      'Gene' = Protein,
      Protein = paste(Protein, Method, sep = "_"),
      Unit = 'NPX'
    )
  
  
  
  #MS data plasma 
  MS_plasma_data <- read_tsv(here('..', '..', 'Data', 'MS', 'plasma', 'Search_output',  "Protein_Report_Plasma.tsv") , show_col_types = FALSE) 
  
  MS_plasma_long <- MS_plasma_data %>%
    filter(!is.na(PG.Genes)) %>%
    select(-c( PG.ProteinDescriptions)) %>%
    pivot_longer(
      cols = -c(PG.Genes, PG.ProteinAccessions),
      names_to = "WellID",
      values_to = "Conc"
    ) %>% 
    mutate(SampleType = 'Plasma',
           WellID = str_extract(WellID, "[A-H][0-9]{1,2}"),
           Conc = log2(Conc)
    ) %>%
    left_join(Olink_data_sel %>% 
                filter(SampleType == 'Plasma') %>%
                select(Samples, SampleID, WellID, Replicate) %>% distinct(), 
              by = c('WellID' = 'WellID'), relationship = "many-to-many") %>%
    rename(c('Protein' = 'PG.Genes', 
             'Concentration' = 'Conc',
             'UniProt' = 'PG.ProteinAccessions')) 
  
  
  #MS data blood  
  MS_blood_data <- read_tsv(here('..', '..', 'Data', 'MS', 'blood', 'Search_output',  "Protein_Report_Blood.tsv"), show_col_types = FALSE) 
  
  MS_blood_long <- MS_blood_data %>%
    filter(!is.na(PG.Genes)) %>%
    select(-c(PG.ProteinDescriptions)) %>%
    pivot_longer(
      cols = -c(PG.Genes, PG.ProteinAccessions),
      names_to = "WellID",
      values_to = "Conc"
    ) %>% 
    mutate(SampleType = 'DBS',
           WellID = str_extract(WellID, "[A-H][0-9]{1,2}"),
           Conc = log2(Conc)
    ) %>%
    left_join(Olink_data_sel %>% 
                filter(SampleType == 'DBS') %>%
                select(Samples, SampleID, WellID, Replicate) %>% distinct(), 
              by = c('WellID' = 'WellID'), relationship = "many-to-many") %>%
    rename(c('Protein' = 'PG.Genes', 
             'Concentration' = 'Conc',
             'UniProt' = 'PG.ProteinAccessions')) 
  
  
  MS_data <- rbind(MS_plasma_long, MS_blood_long) %>%
    mutate(Method = 'DIA') %>%
    select(Samples, SampleType, UniProt,  SampleID,
           Protein, Concentration, Replicate, Method)
  
  # Merge proteins with multiple peptides where one is undetected in one sample type and
  # the other peptide is undetected in the other sample type
  # Those with two different peptides, just merge. Those with more, merge on case-by-case basis
  MS_multi_undet <- MS_data %>%
    mutate(prot_long = paste0(Protein, "_", UniProt)) %>%
    summarise(n_dbs = sum(SampleType == "DBS"),
              n_plasma = sum(SampleType == "Plasma"),
              .by = c(prot_long, Protein)) %>%
    filter(length(Protein) > 1 &
             c(0 %in% n_dbs & 0 %in% n_plasma), .by = Protein) %>%
    add_count(Protein) %>%
    # Don't merge TPM1, TPM2, ANK1, GAPDH
    filter(!Protein %in% c("TPM1", "TPM2", "ANK1", "GAPDH"))
  
  # For those with two peptides, simply change the uniprot to contain the union
  MS_data_merge_two <- MS_data %>% filter(Protein %in% (
    MS_multi_undet %>% filter(n < 3) %>% pull(Protein)
  )) %>%
    mutate(UniProt = str_split(UniProt, ";") %>%
             unlist() %>% unique() %>% paste(collapse = ";"),
           .by = Protein)
  # For those with more, get mean of the different peptides
  MS_data_merge_more <- MS_data %>% filter(Protein %in% (
    MS_multi_undet %>% filter(n > 2) %>% pull(Protein)
  )) %>%
    mutate(UniProt = str_split(UniProt, ";") %>%
             unlist() %>% unique() %>% paste(collapse = ";"),
           .by = Protein) %>%
    summarise(Concentration = mean(Concentration, na.rm = TRUE),
              .by = c(Samples, SampleType, UniProt, SampleID, Protein, Replicate, Method))
  
  MS_data <- MS_data %>% filter(!Protein %in% MS_multi_undet$Protein) %>%
    bind_rows(MS_data_merge_two) %>%
    bind_rows(MS_data_merge_more)
  
  #Caluculate per sample type detectability
  MS_data_det <- MS_data %>%
    group_by(Protein, UniProt, SampleType) %>%
    summarise(
      Detectability = (sum(!is.na(Concentration)) / n()) * 100,
      .groups = "drop"
    ) %>%
    mutate(SampleType = paste0("Detectability_", SampleType)) %>%
    pivot_wider(
      names_from  = SampleType,
      values_from = Detectability
    ) %>%
    mutate(Detectability_DBS = ifelse(is.na(Detectability_DBS), 0, Detectability_DBS),
           Detectability_Plasma = ifelse(is.na(Detectability_Plasma), 0, Detectability_Plasma),
           Detectability = pmin(Detectability_DBS, Detectability_Plasma, na.rm = TRUE))
  
  # Add back to original df by Protein
  MS_data_tot <- MS_data %>%
    left_join(MS_data_det, by = c("Protein" = "Protein", "UniProt" = "UniProt")) %>%
    # Identify protein names that have multiple UniProt IDs
    group_by(Protein) %>%
    mutate(
      has_multi_uniprot = n_distinct(UniProt) > 1
    ) %>%
    ungroup() %>%
    mutate(
      'Gene' = Protein,
      Unit = 'LFQ', 
      Protein = case_when(
        has_multi_uniprot & !is.na(UniProt) ~ paste0(Protein, "_", UniProt),
        TRUE                                ~ Protein
      )
    ) %>%
    select(-has_multi_uniprot) %>% # Drop helper column
    mutate(
      Protein = paste(Protein, Method, sep = "_"),
      LOD = NA,
      Panel = "DIA",
    ) %>%
    mutate(
      across(
        starts_with("Detectability_"),
        ~ replace_na(.x, 0)
      )
    )
  
  
  ###Targeted MS
  
  MS_targeted <- read.csv(here('..', '..', 'Targeted MS', "ProteomEdge_concentrations_DBSvsPlasma_20260204.csv")) 
  
  MS_Tageted_Add_info <- read.csv(here('..', '..', 'Targeted MS', "24005_qreps.csv")) 
  
  # For C3, merge two highly similar peptides with 0/100 vs 100/0 detectability
  MS_targeted <- MS_targeted %>%
    mutate(Peptide = case_when(Peptide %in% c("AAVYHHFISDGVR", "AAVYHHFISDGVRK") ~ "AAVYHHFISDGVR;AAVYHHFISDGVRK",
                               TRUE ~ Peptide))
  
  MS_targeted_data <- MS_targeted %>% 
    left_join(MS_Tageted_Add_info, by = c('Protein' = 'Gene'))  %>%
    rename(c('SampleType' = 'Sample',
             'Concentration' = 'conc_pmol_ul')) %>% 
    mutate(
      WellID = str_extract(well, "[A-H][0-9]{1,2}"),
      Concentration = log2(Concentration)
    ) %>%
    left_join(Olink_data_sel %>% 
                #filter(SampleType == 'Plasma') %>%
                select(Samples, SampleID, WellID, Replicate, SampleType) %>% distinct(), 
              by = c('WellID' = 'WellID', 'SampleType' = 'SampleType' ), relationship = "many-to-many") %>%
    mutate(Method = 'PRM') %>%
    rename(c('UniProt' = 'Uniprot')) %>%
    select(Samples, SampleType,   SampleID, UniProt, Peptide,
           Protein, Concentration, Replicate, Method) %>%
    group_by(Protein) %>%
    mutate(
      has_multi_Peptide = n_distinct(Peptide) > 1
    ) %>%
    ungroup() %>%
    mutate(
      Gene = Protein,
      Unit = 'pmol_ul',
      Protein = case_when(
        has_multi_Peptide & !is.na(Peptide) ~ paste0(Protein, "_", Peptide),
        TRUE                                ~ Protein
      )
    ) %>%
    select(-c(has_multi_Peptide, Peptide, UniProt  )) %>% # Drop helper column
    pivot_wider(
      id_cols = c(Samples, SampleType, SampleID,  Replicate, Method, Unit), 
      names_from = Protein,
      values_from = Concentration
    ) %>%
    pivot_longer(cols = -c(Samples, SampleType,   SampleID, Replicate, Method, Unit), 
                 names_to = 'Protein',
                 values_to = 'Concentration') %>%
    mutate(Gene = str_extract(Protein, "^[^_]+")) %>%
    left_join(MS_Tageted_Add_info %>% select(-Protein), by = c('Gene' = 'Gene'))  %>%
    rename('UniProt' = 'Uniprot') %>%
    select(Samples, SampleType, UniProt,  SampleID, 
           Protein, Concentration, Replicate, Method, Unit, Gene)
  
  
  
  #Caluculate per sample type detectability
  MS_target_det <- MS_targeted_data %>%
    group_by(Protein, UniProt, SampleType) %>%
    summarise(
      Detectability = (sum(!is.na(Concentration)) / n()) * 100,
      .groups = "drop"
    ) %>%
    mutate(SampleType = paste0("Detectability_", SampleType)) %>%
    pivot_wider(
      names_from  = SampleType,
      values_from = Detectability
    ) %>%
    mutate(Detectability_DBS = ifelse(is.na(Detectability_DBS), 0, Detectability_DBS),
           Detectability_Plasma = ifelse(is.na(Detectability_Plasma), 0, Detectability_Plasma),
           Detectability = pmin(Detectability_DBS, Detectability_Plasma, na.rm = TRUE))
  
  # Add back to original df by Protein
  MS_targeted_tot <- MS_targeted_data %>%
    left_join(MS_target_det, by = c("Protein" = "Protein", "UniProt" = "UniProt")) %>%
    # Identify protein names that have multiple UniProt IDs
    mutate(
      Protein = paste(Protein, Method, sep = "_"),
      Panel = "PRM",
      LOD = NA
    ) %>%
    mutate(
      across(
        starts_with("Detectability_"),
        ~ replace_na(.x, 0)
      )
    )
  
  
  #Alamar Data
  
  #NPQ (relative values)
  #Plasma
  Alamar_Plasma_rel_inf <- read.xlsx(here('..', '..', "Alamar","JUX_Bay2_Plasma_INFAQ.xlsx" ), colNames=TRUE, sheet = 2) %>% 
    #mutate(SampleName = str_replace(SampleName, "DBS", "Plasma")) %>%
    select(-AboveReadCutoff) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'Plasma')
  
  Alamar_Plasma_rel_cns <- read_xlsx(here('..', '..', "Alamar2", "Processed_data", "JUX_Bay2_CNS_P.xlsx" ), sheet = 2) %>%
    select(-AboveReadCutoff, -CurveQuant) %>%
    #mutate(SampleName = str_replace(SampleName, "DBS", "Plasma")) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'Plasma')
  
  #DBS
  Alamar_DBS_rel_inf <- read.xlsx(here('..', '..', "Alamar", "JUX_DBS_Bay1_INFAQ.xlsx"), colNames=TRUE, sheet = 2) %>% 
    #mutate(SampleName = str_replace(SampleName, "Plasma", "DBS")) %>%
    select(-AboveReadCutoff) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'DBS')
  
  Alamar_DBS_rel_cns <- read_xlsx(here('..', '..', "Alamar2", "Processed_data", "JUX_Bay1_CNS_D.xlsx" ), sheet = 2) %>%
    select(-AboveReadCutoff, -CurveQuant) %>%
    #mutate(SampleName = str_replace(SampleName, "DBS", "Plasma")) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'DBS')
  
  Alamar_data_tot_rel_inf <- rbind(Alamar_Plasma_rel_inf, Alamar_DBS_rel_inf) 
  
  #Add detectability
  Alamar_data_rel_inf <- Alamar_data_tot_rel_inf %>%
    mutate(Method = 'NULISA') %>%
    filter(str_detect(SampleName, "Plasma|DBS")) %>% 
    mutate(Replicate = str_detect(SampleName, "[a-z]$")) %>%
    separate(SampleName, into = c("SampleType", "Sample"), sep = "-",  remove = FALSE, extra= "drop") %>%
    mutate(Sample = as.numeric(Sample)) %>%
    rename(c('Samples' = 'SampleName', 
             'SampleID' = 'Sample', 
             'Concentration' = 'NPQ', 
             'Gene' = 'Target',
             'UniProt' = 'UniProtID'
    ) ) %>%
    dplyr::select(
      c(Samples, SampleType, UniProt, SampleID,
        Gene, Concentration, Replicate, Method, LOD
      )) %>%
    filter(!Gene == 'mCherry') %>%
    mutate(Protein = paste0(Gene, "_NULISAINF"),
           Panel = "NULISA_INF_REL")
  
  Alamar_data_tot_rel_cns <- rbind(Alamar_Plasma_rel_cns, Alamar_DBS_rel_cns)
  
  Alamar_data_rel_cns <- Alamar_data_tot_rel_cns %>%
    mutate(Method = 'NULISA') %>%
    filter(str_detect(SampleName, "Plasma|DBS")) %>% 
    mutate(Replicate = str_detect(SampleName, "[a-z]$")) %>%
    separate(SampleName, into = c("SampleType", "Sample"), sep = "-",  remove = FALSE, extra= "drop") %>%
    mutate(Sample = as.numeric(Sample)) %>%
    rename(c('Samples' = 'SampleName', 
             'SampleID' = 'Sample', 
             'Concentration' = 'NPQ', 
             'Gene' = 'Target',
             'UniProt' = 'UniProtID'
    ) ) %>%
    dplyr::select(
      c(Samples, SampleType, UniProt, SampleID,
        Gene, Concentration, Replicate, Method, LOD
      )) %>%
    filter(!Gene == 'mCherry') %>%
    mutate(Protein = paste0(Gene, "_NULISACNS"),
           Panel = "NULISA_CNS_REL")
  
  Alamar_data_rel <- rbind(Alamar_data_rel_inf, Alamar_data_rel_cns)
  
  Alamar_data_rel_det <- Alamar_data_rel %>%
    group_by(Protein, SampleType) %>%
    summarise(
      Detectability = mean(Concentration >= LOD, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    mutate(SampleType = paste0("Detectability_", SampleType)) %>%
    pivot_wider(
      names_from  = SampleType,
      values_from = Detectability
    ) %>%
    mutate(Detectability_DBS = ifelse(is.na(Detectability_DBS), 0, Detectability_DBS),
           Detectability_Plasma = ifelse(is.na(Detectability_Plasma), 0, Detectability_Plasma),
           Detectability = pmin(Detectability_DBS, Detectability_Plasma, na.rm = TRUE))
  
  #Add back to original df by Target
  Alamar_data_rel_tot <- Alamar_data_rel %>%
    left_join(Alamar_data_rel_det, by = "Protein")
  
  #Absolute quantification
  #Plasma
  Alamar_Plasma_quant <- read.xlsx(here('..', '..', "Alamar","JUX_Bay2_Plasma_INFAQ.xlsx" ), colNames=TRUE, sheet = 5) %>%
    #mutate(SampleName = str_replace(SampleName, "DBS", "Plasma")) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'Plasma')
  
  #DBS
  Alamar_DBS_quant <- read.xlsx(here('..', '..', "Alamar", "JUX_DBS_Bay1_INFAQ.xlsx"), colNames=TRUE, sheet = 5) %>%
    #mutate(SampleName = str_replace(SampleName, "Plasma", "DBS")) %>%
    filter(SampleType == 'Sample') %>%
    mutate(SampleType = 'DBS')
  
  
  Alamar_data_tot_quant <- rbind(Alamar_Plasma_quant, Alamar_DBS_quant)
  
  Alamar_data_quant <- Alamar_data_tot_quant %>%
    rename_with(function(x) str_replace(x, "\\.", " ")) %>%
    mutate(Method = 'NULISA') %>%
    filter(str_detect(SampleName, "Plasma|DBS")) %>%
    mutate(across(matches("Conc|LOD|LoQ", ignore.case = FALSE), as.numeric)) %>%
    mutate(Replicate = str_detect(SampleName, "[a-z]$")) %>%
    separate(SampleName, into = c("SampleType", "Sample"), sep = "-",  remove = FALSE, extra= "drop") %>%
    mutate(Sample = as.numeric(Sample)) %>%
    dplyr::rename(Samples = SampleName,
                  SampleID = Sample,
                  Protein = Target,
                  UniProt = UniProtID,
                  Concentration = `Conc (pg/mL`,
                  LOD = `LOD (pg/mL)`,
                  LLOQ = `LLoQ (pg/mL)`,
                  ULOQ = `ULoQ (pg/mL)`
    ) %>%
    mutate(
      Gene = Protein,
      Protein = paste0(Protein, "_", Method, "_AQ"),
      Panel = "NULISA_INF_ABS",
      Unit = 'pg/mL'
    ) %>%
    select(
      Samples, SampleType, UniProt, SampleID, Gene,
      Protein, Panel, Concentration, Replicate, Method, LOD, LLOQ, ULOQ, Unit
    )
  
  #Add detectability
  # Use LOQ if LOD is not available
  Alamar_data_quant_det <- Alamar_data_quant %>%
    group_by(Protein, SampleType) %>%
    mutate(Detectability = case_when(
      !is.na(LOD) ~ sum(Concentration >= LOD, na.rm = TRUE) / n() * 100,
      TRUE ~ (sum(Concentration >= LLOQ & Concentration <= ULOQ, na.rm = TRUE) / n()) * 100
    )) %>%
    # mutate(Detectability = (sum(Concentration >= LLOQ & Concentration <= ULOQ, na.rm = TRUE) / n()) * 100) %>%
    ungroup() %>%
    distinct(SampleType, Protein, Detectability) %>%
    mutate(SampleType = paste0("Detectability_", SampleType)) %>%
    pivot_wider(id_cols = Protein, names_from = SampleType, values_from = Detectability) %>%
    mutate(Detectability = pmin(Detectability_DBS, Detectability_Plasma, na.rm = TRUE))
  
  # # Add back to original df by Target
  Alamar_data_quant <- Alamar_data_quant %>%
    left_join(Alamar_data_quant_det, by = "Protein") %>%
    mutate(Concentration = log2(Concentration))
  
  Alamar_out <- Alamar_data_rel_tot %>%
    mutate(
      Unit = "NPQ",
      LLOQ = NA,
      ULOQ = NA
    ) %>%
    bind_rows(Alamar_data_quant) %>%
    # Remove proteins according to recommendation from Alamar
    filter(!Gene %in% c('CRP', 'KNG1')) #Calculated based on reverse curve,
  
  #Join data from Olink, MS and Alamar
  Data_join <- bind_rows(ungroup(Olink_data_tot), 
                         ungroup(MS_data_tot), 
                         ungroup(MS_targeted_tot),
                         ungroup(Alamar_out))
  
  
  sample_info <- read.xlsx(here('..', '..', "Sample_information", "Sample_infomation_updated.xlsx"), colNames=TRUE)
  
  
  sample_info <- as.data.frame(sample_info) %>%
    rename_with(function(x) str_replace_all(x, "\\.", " "))
  
  sample_info_processed <- sample_info %>%
    mutate(
      SampleID = parse_number(`Subject number`) 
    )
  
  sample_data <- Data_join %>%
    inner_join(sample_info_processed, by = c("SampleID" = "SampleID")) %>%
    mutate(SampleType = as.factor(SampleType)) %>%
    mutate(SampleType = relevel(SampleType, ref = "Plasma")) %>%
    rename( Sex = `Sex F /M`,
            Age = `Age group`)
  
  protein_info_new <- read_delim(here('..', '..', "Processed_data", 'proteinatlas_search_20251216.tsv'), col_names=TRUE, show_col_types = FALSE) 
  
  protein_info_selected <- protein_info_new %>% 
    select("Gene", "Uniprot", "Gene description", "Secretome location", "Secretome function",
           "Blood expression cluster", "Tissue expression cluster", "Brain expression cluster",
           "Cell line expression cluster", "Single cell expression cluster",
           "Blood concentration - Conc. blood MS [pg/L]")
  
  sample_data <- sample_data %>% left_join(protein_info_selected, by = c('Gene' = 'Gene', 'UniProt' = 'Uniprot') )
  
  
  
  # Keep the old column names for using later when saving a file for the app
  old_colnames <- colnames(sample_data)
  
  sample_data <- sample_data %>%
    rename(date = `Date (dd-mmm-yyyy)`,
           medicine = `Medicin YES/NO`,
           herbal = `Herbal medicine / Dietary supplements`,
           samplenum = SampleID,
           blood_conc_ms = `Blood concentration - Conc. blood MS [pg/L]`) %>%
    rename_with(function(x) {
      tolower(x) %>%
        str_replace_all(" ", "_") %>%
        str_replace_all("\\(|\\)", "") %>%
        str_replace_all("/", "_")
    })
  
  names(old_colnames) <- colnames(sample_data)
  
  # Split the info into wide format data frames
  metadata <- list(
    samp_info = sample_data %>%
      select(samples, sampletype, samplenum, replicate,
             date, age, sex, medicine, herbal,
             drugs, nicotine, comments, sample2centrifuge,
             centrifuge2freezer, sample2freezer, time_centrifugation) %>%
      distinct() %>%
      # Make a sample ID which includes which replicate it is
      mutate(sampleid = str_extract(samples, "\\d+.*")) %>%
      # Make a rough numeric age variable (take mean of age range)
      mutate(age_num = str_extract_all(age, "\\d+")) %>%
      mutate(age_num = map_dbl(age_num, function(x) {
        mean(as.numeric(x))
      })),
    prot_info = sample_data %>%
      select(protein, method, uniprot, gene, panel, detectability_dbs, detectability_plasma,
             unit, gene_description, contains("secretome"), contains("cluster"),
             blood_conc_ms) %>%
      distinct()
  )
  
  # Get the LOD values for PEA
  pea_lod <- sample_data %>%
    filter(method == "PEA") %>%
    select(protein, lod) %>%
    distinct()
  
  # LODs, LLOQs, and ULOQs are different for different sample types in NULISA
  nulisa_lod <- sample_data %>%
    filter(method == "NULISA") %>%
    select(protein, sampletype, lod, lloq, uloq) %>%
    distinct()
  

  return(list(
    "metadata" = metadata,
    "data" = pivot_wider(sample_data, id_cols = samples, names_from = protein, values_from = concentration),
    "old_colnames" = old_colnames,
    "pea_lod" = pea_lod,
    "nulisa_lod" = nulisa_lod
  ))
  
}

