# R Notebook: Game Trends Literature Analysis
# Purpose: analysis of trends in Web Of Science Journal articles on huntable and non-huntable species"

#===================================================================
# SETUP
#===================================================================

#Load libraries
library(dplyr)
library(ggplot2)
library(tidyverse)
library(mgcv)
library(emmeans)
library(MASS)
library(forecast)
library(scales)
library(purrr)
library(gridExtra)

# setwd
# Read CSV file
data <- read.csv("gametrends.csv")


#===================================================================
# DATA CLEANING
#===================================================================

data <- data %>% #inconsistency in naming
  mutate(Group = case_when(
    Group == "Gamebirds" ~ "Gamebird",
    TRUE ~ Group
  ))


data <- data %>% #amend 'huntable' status assigned to non quarry species
  mutate(huntable = case_when(
    Group %in% c("Tit", "Seals", "Crows") ~ "no",  # Set these species to 'no'
    TRUE ~ huntable
  ))

#CLEAN UP MORE MOLECULAR PAPERS
# Define terms to exclude
excluded_terms1 <- c(
  "Architecture", "Area Studies", "Biochemistry & Molecular Biology", "Biotechnology & Applied Microbiology", "Allergy", "Cardiac & Cardiovascular Systems",
  "Clinical Neurology", "Information Science", "Linguistics & Language", "Oncology", "Obstetrics & Gynecology", "Nuclear Science & Technology"
)

excluded_terms2<- c( "Area Studies","Biochemistry & Molecular Biology", "Biotechnology & Applied Microbiology", "Allergy", "Acoustics", "Agronomy", "Cardiac & Cardiovascular Systems",
                     "Cell Biology", "Clinical Neurology", "Construction", "Developmental Biology", "Endocrinology & Metabolism", "Information Science", "Linguistics", 
                     "Oncology", "Psychology", "Obstetrics & Gynecology", "Opthalmology", "Nuclear Science & Technology"
)


# Filter all the data
litdata_clean <- data %>%
  filter(
    !(
      str_detect(WoS.Categories, str_c(excluded_terms1, collapse = "|")) )
  )

# Filter the Elk data
litdata_clean2 <- litdata_clean %>%
  filter(
    !(
      Species == "Elk" &
        str_detect(WoS.Categories, str_c(excluded_terms2, collapse = "|")) &
        !str_detect(str_to_lower(Article.Title), "chronic wasting")
    )
  )

#Remove recent and old papers #
litdata_clean3 <- litdata_clean2 %>%
  dplyr::filter(Year <= 2023) #remove years after 2024 data as it's incomplete
litdata_clean3 <- litdata_clean3 %>%
  filter(Year >= 1975) #remove years before 1975 data as it's incomplete



litdata<-litdata_clean3
#write.csv(litdata, "cleaned_game_trends_data.csv", row.names=FALSE)


#===================================================================
# CLEANED DATA LOAD IN
#===================================================================
litdata<- read.csv("cleaned_game_trends_data.csv")

summary_statistics <- litdata %>%
  group_by(huntable) %>%
  summarise(
    total_papers = n(),  # Count of papers
    unique_species_count = n_distinct(Species),  # Count of unique species
    mean_year = mean(Year, na.rm = TRUE),  # Mean year of publication
    sd_year = sd(Year, na.rm = TRUE),  # Standard deviation of year of publication
    .groups = 'drop'
  )

unique(litdata$Species)
litdata %>%
  summarise(
    unique_papers = n_distinct(UT..Unique.WOS.ID.)
  )

print(summary_statistics)

# CREATE SEPARATE HUNTABLE V COMPARATOR DATASETS
#===================================================================
#Subset data to look at huntable/non-huntable species only
# Filter rows where 'huntable' is 'yes'
filtered_data <- litdata %>% filter(huntable == "yes")
filtered_data %>%
  summarise(
    unique_papers = n_distinct(UT..Unique.WOS.ID.)
  )

non_huntable<-litdata%>%filter(huntable=="no")


paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    Year = first(Year),
    
    huntable = case_when(
      any(huntable == "yes") ~ "yes",
      TRUE ~ "no"
    ),
    
    North.America = max(North.America),
    UK = max(UK),
    EU_not_UK = max(EU_not_UK),
    
    .groups = "drop"
  )

paperdata %>%
  summarise(
    unique_papers = n_distinct(UT..Unique.WOS.ID.)
  )

huntable_papers <- paperdata %>%
  filter(huntable == "yes")
n_distinct(huntable_papers$UT..Unique.WOS.ID.)
#===================================================================
# DATASET DESCRIPTION
#===================================================================

paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    UT = first(UT..Unique.WOS.ID.),
    Year = first(Year),
    huntable = case_when(
      any(huntable == "yes") ~ "yes",
      TRUE ~ "no"
    ),
    .groups = "drop"
  )

# TOTAL PAPERS (de-duplicated)
total_papers <- nrow(paperdata)

# Split by category
paper_split <- paperdata %>%
  count(huntable) %>%
  mutate(percent = n / sum(n) * 100)

total_papers
paper_split

paper_split_wide <- paper_split %>%
  tidyr::pivot_wider(names_from = huntable, values_from = c(n, percent))

#===================================================================
# ANALYSIS 1a - PAPER TRENDS OVER TIME IN 3 REGIONS
#===================================================================
paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    Year = first(Year),
    
    huntable = case_when(
      any(huntable == "yes") ~ "yes",
      TRUE ~ "no"
    ),
    
    North.America = max(North.America),
    UK = max(UK),
    EU_not_UK = max(EU_not_UK),
    
    .groups = "drop"
  )

# 1a. Calculate prop of huntable species papers per region per year
proportion_df <- paperdata %>%
  pivot_longer(cols = c("North.America", "UK", "EU_not_UK"),
               names_to = "region", values_to = "region_value") %>%
  filter(region_value == 1) %>%
  group_by(region, Year, huntable) %>%
  summarise(papers_count = n(), .groups = 'drop') %>%
  group_by(region, Year) %>%
  mutate(total_papers = sum(papers_count),
         proportion_huntable = ifelse(huntable == "yes", papers_count / total_papers, NA)) %>%
  filter(huntable == "yes")



# Calculate the average proportion of huntable papers and standard error per region
average_proportion_df <- proportion_df %>%
  group_by(region) %>%
  summarise(
    average_proportion = mean(proportion_huntable, na.rm = TRUE),
    sd_proportion = sd(proportion_huntable, na.rm = TRUE),
    se_proportion = sd(proportion_huntable, na.rm = TRUE) / sqrt(n()),
    .groups = 'drop'
  )

print(average_proportion_df)


# 1b. Test for significance

#ANOVA 
anova_result <- aov(proportion_huntable ~ region, data = proportion_df)
summary(anova_result) #significant - do post hoc test

# Follow-up post-hoc test if ANOVA is significant
# perform pairwise comparisons between regions
TukeyHSD(anova_result)

# SHOW ABSOLUTE VALES FOR SUPP INFO #
# Prepare absolute counts
abs_counts <- paperdata %>%
  pivot_longer(
    cols = c("North.America", "UK", "EU_not_UK"),
    names_to = "region",
    values_to = "region_value"
  ) %>%
  filter(region_value == 1) %>%
  group_by(region, Year, huntable) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(
    region = factor(
      region,
      levels = c("UK", "North.America", "EU_not_UK"),
      labels = c("UK", "N. America", "Europe (excl. UK)")
    )
  )

# Supp info figure S1: absolute publication counts
ggplot(abs_counts, aes(x = Year, y = n, fill = huntable)) +
  geom_col(width = 0.8) +
  facet_wrap(~region, scales = "fixed") +
  scale_fill_manual(
    values = c(
      "yes" = "#CC79A7",
      "no"  = "#999999"
    ),
    labels = c(
      "yes" = "Huntable species",
      "no"  = "Comparator species"
    )
  ) +
  labs(
    x = "Year",
    y = "Number of papers",
    fill = "Species status"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.line = element_line(color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )


total_by_year <- paperdata %>%
  pivot_longer(
    cols = c("North.America", "UK", "EU_not_UK"),
    names_to = "region",
    values_to = "region_value"
  ) %>%
  filter(region_value == 1) %>%
  group_by(region, Year) %>%
  summarise(total_papers = n(), .groups = "drop")

lm(total_papers ~ Year, data = total_by_year)

lm_region <- lm(total_papers ~ Year * region, data = total_by_year)
summary(lm_region)

absolute_summary <- total_by_year %>%
  mutate(region = case_when(
    region == "North.America" ~ "North America",
    region == "EU_not_UK" ~ "Europe (excl. UK)",
    region == "UK" ~ "UK"
  )) %>%
  dplyr::select(region, Year, total_papers)

# ANALYSIS 1a RERUN - USING GAM
#===================================================================
#load libraries
library(mgcv)
library(ggplot2)


proportion_df$region <- factor(
  proportion_df$region,
  levels = c("North.America", "EU_not_UK", "UK")
)

###GLM V GAMS

#Look at changes in proportion huntable over time by region

glm_model <- glm(proportion_huntable ~ region +region*Year, 
                 data = proportion_df, 
                 family = binomial(link = "logit"),
                 weights = total_papers) 

summary(glm_model)


gam_model <- gam(
  proportion_huntable ~ region +
    s(Year, by = region, k = 15),
  weights = total_papers,
  family = binomial(link = "logit"),
  data = proportion_df,
  method = "REML"
)

summary(gam_model)
gam.check(gam_model)

AIC(glm_model)
AIC(gam_model)

plot(gam_model, pages = 1)


# Ensure factor order & consistent colours
proportion_df$region <- factor(
  proportion_df$region,
  levels = c("North.America", "EU_not_UK", "UK")
)

region_cols <- c(
  "North.America" = "#0072B2",
  "EU_not_UK" = "#009E73",
  "UK" = "#D55E00"
)

# Create prediction grid
newdat <- expand.grid(
  Year = seq(min(proportion_df$Year), max(proportion_df$Year), length.out = 200),
  region = levels(proportion_df$region),
  total_papers = 1
)

# Predict on link scale with SEs
pred <- predict(gam_model, newdata = newdat, type = "link", se.fit = TRUE)

newdat$fit <- pred$fit
newdat$se  <- pred$se.fit

# Back-transform to response scale
newdat$proportion <- plogis(newdat$fit)
newdat$lower <- plogis(newdat$fit - 1.96 * newdat$se)
newdat$upper <- plogis(newdat$fit + 1.96 * newdat$se)

# Plot
ggplot() +
  geom_point(
    data = proportion_df,
    aes(x = Year, y = proportion_huntable, colour = region, shape=region),
    alpha = 0.9,
    show.legend = FALSE
  ) +
  geom_ribbon(
    data = newdat,
    aes(x = Year, ymin = lower, ymax = upper, fill = region),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(
    data = newdat,
    aes(x = Year, y = proportion, colour = region),
    linewidth = 1
  ) +
  scale_colour_manual(
    values = region_cols,
    labels = c(
      "North.America" = "N. America",
      "EU_not_UK" = "Europe (excl. UK)",
      "UK" = "UK"
    )
  ) +
  scale_fill_manual(
    values = region_cols,
    labels = c(
      "North.America" = "N. America",
      "EU_not_UK" = "Europe (excl. UK)",
      "UK" = "UK"
    )
  ) +
  labs(
    x = "Year",
    y = "Proportion of papers on hunatable species"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.line = element_line(color = "black"),     
    panel.grid.major.x = element_blank(),            
    panel.grid.minor.x = element_blank()
  )


#===================================================================
#ANALYSIS 2- PAPER CITATION RATES (normalised by paper age)
#===================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(MASS)      
library(emmeans)

litdata <- litdata %>%
  mutate(
    North.America = ifelse(is.na(North.America), 0, North.America),
    UK = ifelse(is.na(UK), 0, UK),
    EU_not_UK = ifelse(is.na(EU_not_UK), 0, EU_not_UK)
  )

#2a. Create single paper dataset
paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    Year = first(Year),
    
    huntable = case_when(
      any(huntable == "yes") ~ "yes",
      TRUE ~ "no"
    ),
    
    Cited.Reference.Count = if (all(is.na(Cited.Reference.Count))) NA_real_ 
    else max(Cited.Reference.Count, na.rm = TRUE),
    
    North.America = max(North.America),
    UK = max(UK),
    EU_not_UK = max(EU_not_UK),
    
    .groups = "drop"
  )

# 2b. Create normalized citations per year
paperdata <- paperdata %>%
  mutate(
    paper_age = 2025 - Year + 1,  # adjust as needed for last year of dataset
    citations_per_year = Cited.Reference.Count / paper_age
  )

# 2c. Reshape to long format by region
paperdata_long <- paperdata %>%
  pivot_longer(
    cols = c(North.America, EU_not_UK, UK),
    names_to = "region",
    values_to = "has_author"
  ) %>%
  filter(has_author == 1) %>%
  dplyr::select(-has_author)


# 2d. Summarize normalized citations
citation_summary <- paperdata_long %>%
  group_by(region, huntable) %>%
  summarise(
    mean_citations = mean(citations_per_year, na.rm = TRUE),
    se_citations   = sd(citations_per_year, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(region = factor(region, levels = c("North.America", "EU_not_UK", "UK")))


citation_summary


# 2e.  Negative Binomial with an offset fo paper age
nb_model <- glm.nb(
  Cited.Reference.Count ~ region * huntable + offset(log(paper_age)),
  data = paperdata_long)

summary(nb_model)


# 2f. Estimated marginal means & pairwise comparisons
emm_results <- emmeans(
  nb_model,
  ~ huntable | region,
  at = list(paper_age = 1),  # <-- force per-year rate
  type = "response"
)

emm_results

emm_link <- emmeans(
  nb_model,
  ~ huntable | region,
  offset = 0
)

regional_effects <- contrast(
  emm_link,
  method = list("Huntable - non-huntable" = c(-1, 1))
)

summary(regional_effects, infer = TRUE)

pairwise_comparisons <- contrast(
  emm_results,
  method = "pairwise",
  ratio = TRUE       
)
summary(pairwise_comparisons, infer = TRUE)

# 2g. Plot normalised citations per paper
emm_df <- as.data.frame(emm_results)

plot_citations <- ggplot(
  emm_df,
  aes(x = region, y = response, fill = huntable)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    position = position_dodge(0.8),
    width = 0.25  ) +
  labs(   x = "Region",
          y = "Citations per Paper per Year"  ) +
  scale_x_discrete(labels = c(
    "North.America" = "North America",
    "EU_not_UK"     = "Europe (excl. UK)",
    "UK"            = "United Kingdom"  )) +
  scale_fill_manual(
    values = c("yes" = "#006400", "no" = "#8B0000"),
    name = "Huntable"  ) +
  theme_classic() +
  theme(    axis.title = element_text(size = 14),
            axis.text  = element_text(size = 12)  )

plot_citations


emm_df %>%
  dplyr::select(region, huntable, response) %>%
  pivot_wider(names_from = huntable, values_from = response) %>%
  mutate(
    absolute_diff = yes - no,
    relative_diff = (yes - no) / no * 100  
  )

citation_check <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    citation_values = n_distinct(Cited.Reference.Count),
    .groups = "drop"
  )

table(citation_check$citation_values)


#===================================================================
# ANALYSIS 3 - COMPARE PROP OF PUBLICATIONS ON SPECIES GROUPS IN EACH REGION
#===================================================================

#  Reshape data to long format and relabel regions 
long_data <- filtered_data %>%
  pivot_longer(cols = c(North.America, EU_not_UK, UK), 
               names_to = "Region", 
               values_to = "Presence") %>%
  filter(Presence == 1) %>%  
  mutate(Region = case_when(
    Region == "EU_not_UK" ~ "Europe",
    Region == "UK" ~ "UK",
    Region == "North.America" ~ "North America",
    TRUE ~ Region
  ))

#  Count occurrences of each Group in each Region and calculate proportions 
region_proportions <- long_data %>%
  group_by(Region, Group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Region) %>%
  mutate(proportion = count / sum(count))  


# 3a - Bar plot of species groups per region

cb_palette <- c(
  "#0072B2",  # blue
  "#E69F00",  # orange
  "#009E73",  # green
  "#D55E00",  # vermillion
  "#CC79A7",  # purple
  "#F0E442",  # yellow
  "#56B4E9",  # light blue
  "#999999"   # grey 
)

Analysis1_plot1 <- ggplot(region_proportions, aes(x = Region, y = proportion, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = cb_palette) +
  theme_classic() +
  labs(
    x = "Region",
    y = "Proportion of Records",
    fill = "Species Group"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


# 3b - Pairwise proportion tests between regions (species groups)

# Calculate total publications per region (all groups combined)
total_pubs_region <- region_proportions %>%
  group_by(Region) %>%
  summarise(total = sum(count), .groups = "drop")

# Join total publications to the main data
data_with_totals <- region_proportions %>%
  left_join(total_pubs_region, by = "Region")

# All pairs of regions to compare
region_pairs <- combn(unique(data_with_totals$Region), 2, simplify = FALSE)

# Function to run pairwise proportion test for a group and two regions
run_prop_test <- function(group, region1, region2) {
  subdata <- data_with_totals %>%
    filter(Group == group, Region %in% c(region1, region2))
  
  if(nrow(subdata) < 2) {
    return(tibble(Group = group,
                  Region1 = region1,
                  Region2 = region2,
                  prop1 = NA_real_,
                  prop2 = NA_real_,
                  p_value = NA_real_))
  }
  
  counts <- subdata$count
  totals <- subdata$total
  
  test <- prop.test(x = counts, n = totals)
  
  tibble(
    Group = group,
    Region1 = region1,
    Region2 = region2,
    prop1 = counts[which(subdata$Region == region1)] / totals[which(subdata$Region == region1)],
    prop2 = counts[which(subdata$Region == region2)] / totals[which(subdata$Region == region2)],
    p_value = test$p.value
  )
}

# Run tests for all groups and all region pairs
all_results <- map_dfr(unique(data_with_totals$Group), function(g) {
  map_dfr(region_pairs, ~run_prop_test(g, .x[1], .x[2]))
})

# Format proportions as percentages
all_results <- all_results %>%
  mutate(across(c(prop1, prop2), ~ round(.x * 100, 1))) %>%
  arrange(Group, p_value)

print(all_results)

#===================================================================
# ANALYSIS 4a - DEER COMPARISON BY REGION (WITH REGION-SPECIFIC SPECIES)
#===================================================================
library(dplyr)
library(ggplot2)
library(tidyr)
library(forcats)
library(purrr)
library(gridExtra)

# 4.1. Define species of interest per region
deer_species_of_interest <- list(
  UK = c("Chinese water deer", "Fallow deer", "Muntjac deer", "Red deer", "Roe deer", "Sika deer"),
  US = c("White-tailed deer", "Mule deer", "Elk", "Moose", "Red deer", "Sika deer"),
  EU = c("Chinese water deer", "Fallow deer", "Muntjac deer", "Red deer", "Roe deer", 
         "Sika deer", "Moose", "Elk", "White-tailed deer")
)

# 4.2.  Filter data by region and species of interest
deer_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, Group == "Deer", Species %in% deer_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1, Group == "Deer", Species %in% deer_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1, Group == "Deer", Species %in% deer_species_of_interest$EU)
)

# 4.3. Function to create summary table and plot per region (Top 10 species only)
create_species_plot <- function(df, region_name, fill_color) {
  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%  # ✅ Keep only top 10 species
    mutate(Percentage = round(Count / sum(Count) * 100, 1))
  
  print(paste("Top 10 deer species in", region_name))
  print(species_summary)
  
  plot <- ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(title = paste("Top 10", region_name, "Deer Species by Publication Percentage"),
         x = "Species",
         y = "Percentage of species-publication records")
  
  return(plot)
}


library(dplyr)
library(ggplot2)
library(forcats)
library(patchwork)

# 4.4. Function to create a plot per region
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    distinct(UT..Unique.WOS.ID., Species) %>%
    count(Species, name = "Count") %>%
    mutate(
      Region_total = sum(Count),
      Percentage = round((Count / Region_total) * 100, 1)
    ) %>%
    arrange(desc(Count), Species) %>%
    slice_head(n = 10)
  
  ggplot(species_summary,
         aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of species-publication records"
    )
}

region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# Generate plots per region
plots <- Map(
  function(df, region) {
    create_species_plot(df, region_colors[[region]])
  },
  deer_data_regions,
  names(deer_data_regions)
)

# 4.5. Combine with patchwork and panel labels
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left
    plot.tag = element_text(face = "bold", size = 12)
  )

# 4.6 FULL SPECIES TABLE (correct denominators, all species)
deer_species_table <- bind_rows(
  lapply(names(deer_data_regions), function(region_name) {
    
    df <- deer_data_regions[[region_name]]
    
    region_table <- df %>%
      distinct(UT..Unique.WOS.ID., Species) %>%
      count(Species, name = "Count") %>%
      mutate(
        Region = region_name,
        Region_total = sum(Count),
        Percentage = round((Count / Region_total) * 100, 1)
      ) %>%
      arrange(desc(Count))
    
    return(region_table)
  })
)

deer_species_table

#===================================================================
# ANALYSIS 4b - GAMEBIRD COMPARISON BY REGION (WITH REGION-SPECIFIC SPECIES)
#===================================================================
library(dplyr)
library(ggplot2)
library(forcats)
library(patchwork)

# 4.1. Define species-of-interest per region
game_species_of_interest <- list(
  UK = c("Black grouse", "Capercaillie", "Common pheasant", 
         "Grey partridge", "Red Grouse", "Red-legged partridge", "Rock Ptarmigan"),
  US = c("Bobwhite quail", "California quail", "Dusky grouse", "Gambel's quail", 
         "Mearn's quail", "Mountain quail", "Prairie chicken", "Ruffed grouse", 
         "Sage grouse", "Scaled quail", "Sharp-tailed grouse", "Wild turkey"),
  EU = c("Barbary partridge", "Capercaillie", "Common pheasant", "Common quail",
         "Grey partridge", "Hazel grouse", "Red-legged partridge","Red Grouse", 
         "Rock Ptarmigan","Willow Grouse")
)

# 4.2. Filter data per region
game_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1,
                                Group == "Gamebird", Species %in% game_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1, 
                                Group == "Gamebird", Species %in% game_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1, 
                                Group == "Gamebird", Species %in% game_species_of_interest$EU)
)


# 4.3. Function to create a plot per region (Top 10 species only)
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    distinct(UT..Unique.WOS.ID., Species) %>%
    count(Species, name = "Count") %>%
    mutate(
      Region_total = sum(Count),
      Percentage = round((Count / Region_total) * 100, 1)
    ) %>%
    arrange(desc(Count), Species) %>%
    slice_head(n = 10)
  
  ggplot(species_summary,
         aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of species-publication records"
    )
}

# 4.4. Colour-blind friendly palette
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# 4.5. Generate plots per region
plots <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  game_data_regions,
  names(game_data_regions)
)

# Combine with patchwork and add panel labels
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# 4.6. FULL SPECIES TABLE - GAMEBIRD
game_species_table <- bind_rows(
  lapply(names(game_data_regions), function(region_name) {
    
    df <- game_data_regions[[region_name]]
    
    region_table <- df %>%
      distinct(UT..Unique.WOS.ID., Species) %>%
      count(Species, name = "Count") %>%
      mutate(
        Region = region_name,
        Region_total = sum(Count),
        Percentage = round((Count / Region_total) * 100, 1)
      ) %>%
      arrange(desc(Count))
    
    return(region_table)
  })
)

game_species_table

#===================================================================
# ANALYSIS 4c - DUCK COMPARISON BY REGION
#===================================================================

# 4.1. Define species-of-interest per region
duck_species_of_interest <- list(
  UK = c("Common eider", "Common goldeneye", "Common pochard", "Eurasian teal",
         "Eurasian wigeon", "Gadwall", "Garganey", "Greater scaup",
         "King eider", "Mallard", "Tufted duck", "Spectacled eider",
         "Stellar's eider"),
  US = c("American teal", "American wigeon", "Black duck", "Blue-winged teal",
         "Bufflehead", "Canvasback", "Common goldeneye", "Gadwall",
         "Greater scaup", "King eider", "Lesser scaup", "Mallard",
         "Mexican duck", "Mottled duck", "Northern pintail", "Redhead",
         "Ring-necked duck", "Shoveler", "Spectacled eider", "Stellar's eider",
         "Wood duck"),
  EU = c("Common eider", "Common goldeneye", "Common pochard", "Eurasian teal",
         "Eurasian wigeon", "Gadwall", "Garganey", "Greater scaup",
         "King eider", "Mallard", "Tufted duck", "Spectacled eider",
         "Stellar's eider")
)

# 4.2. Filter data per region
duck_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1,
                                Group == "Duck", Species %in% duck_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1,
                                Group == "Duck", Species %in% duck_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1, 
                                Group == "Duck", Species %in% duck_species_of_interest$EU)
)

# 4.3. Function to create a plot per region (Top 10 species only)
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    distinct(UT..Unique.WOS.ID., Species) %>%
    count(Species, name = "Count") %>%
    mutate(
      Region_total = sum(Count),
      Percentage = round((Count / Region_total) * 100, 1)
    ) %>%
    arrange(desc(Count), Species) %>%
    slice_head(n = 10)
  
  ggplot(species_summary,
         aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of species-publication records"
    )
}

# 4.4. Colour-blind friendly palette
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# 4.5. Generate plots per region
plots <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  duck_data_regions,
  names(duck_data_regions)
)

# Combine plots with patchwork and panel labels ---
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# 4.6. FULL SPECIES TABLE - DUCK
duck_species_table <- bind_rows(
  lapply(names(duck_data_regions), function(region_name) {
    
    df <- duck_data_regions[[region_name]]
    
    region_table <- df %>%
      distinct(UT..Unique.WOS.ID., Species) %>%
      count(Species, name = "Count") %>%
      mutate(
        Region = region_name,
        Region_total = sum(Count),
        Percentage = round((Count / Region_total) * 100, 1)
      ) %>%
      arrange(desc(Count))
    
    return(region_table)
  })
)

duck_species_table

#===================================================================
# ANALYSIS 4d - GOOSE COMPARISON BY REGION
#===================================================================

# 4.1. Define species-of-interest per region
goose_species_of_interest <- list(
  UK = c("Greylag goose", "Pink-footed goose", "Barnacle goose"),
  US = c("Canada goose", "Cackling goose", "Snow goose", "Ross's goose", 
         "Greater white-fronted goose", "Brant goose", "Emperor goose"),
  EU = c("Greylag goose", "Pink-footed goose", "Barnacle goose", 
         "Greater white-fronted goose", "Tundra bean goose")
)

# 4.2. Filter data per region
goose_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, 
                                Group == "Goose", Species %in% goose_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1,
                                Group == "Goose", Species %in% goose_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1,
                                Group == "Goose", Species %in% goose_species_of_interest$EU)
)

# 4.3. Function to create a plot per region (Top 10 species only)
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    distinct(UT..Unique.WOS.ID., Species) %>%
    count(Species, name = "Count") %>%
    mutate(
      Region_total = sum(Count),
      Percentage = round((Count / Region_total) * 100, 1)
    ) %>%
    arrange(desc(Count), Species) %>%
    slice_head(n = 10)
  
  ggplot(species_summary,
         aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of species-publication records"
    )
}

# 4.4. Colour-blind friendly palette
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# 4.5. Generate plots per region
plots_goose <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  goose_data_regions,
  names(goose_data_regions)
)

# Combine plots with patchwork and panel labels
wrap_plots(plots_goose, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# 4.6. FULL SPECIES TABLE - GOOSE
goose_species_table <- bind_rows(
  lapply(names(goose_data_regions), function(region_name) {
    
    df <- goose_data_regions[[region_name]]
    
    region_table <- df %>%
      distinct(UT..Unique.WOS.ID., Species) %>%
      count(Species, name = "Count") %>%
      mutate(
        Region = region_name,
        Region_total = sum(Count),
        Percentage = round((Count / Region_total) * 100, 1)
      ) %>%
      arrange(desc(Count))
    
    return(region_table)
  })
)

goose_species_table

#===================================================================
# ANALYSIS 4e - WADER COMPARISON BY REGION
#===================================================================

# 4.1. Define species-of-interest per region
wader_species_of_interest <- list(
  UK = c("Eurasian woodcock", "Common snipe", "Jack snipe", 
         "Eurasian golden plover", "Common coot", "Common moorhen"),
  
  US = c("American woodcock", "Wilson's snipe", "American coot"),
  
  EU = c("Eurasian woodcock", "Common snipe", "Jack snipe", 
         "Eurasian golden plover", "Common coot", "Common moorhen")
)

# 4.2. Filter data per region
wader_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, 
                                Group == "Wader", Species %in% wader_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1,
                                Group == "Wader", Species %in% wader_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1,
                                Group == "Wader", Species %in% wader_species_of_interest$EU)
)

# 4.3. Function to create a plot per region (Top 10 species only
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    distinct(UT..Unique.WOS.ID., Species) %>%
    count(Species, name = "Count") %>%
    mutate(
      Region_total = sum(Count),
      Percentage = round((Count / Region_total) * 100, 1)
    ) %>%
    arrange(desc(Count), Species) %>%
    slice_head(n = 10)
  
  ggplot(species_summary,
         aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of species-publication records"
    )
}

# 4.4. Colour-blind friendly palette
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# 4.5. Generate plots per region
plots_wader <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  wader_data_regions,
  names(wader_data_regions)
)

# Combine plots with patchwork and panel labels
wrap_plots(plots_wader, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# 4.6. FULL SPECIES TABLE - WADER
wader_species_table <- bind_rows(
  lapply(names(wader_data_regions), function(region_name) {
    
    df <- wader_data_regions[[region_name]]
    
    region_table <- df %>%
      distinct(UT..Unique.WOS.ID., Species) %>%
      count(Species, name = "Count") %>%
      mutate(
        Region = region_name,
        Region_total = sum(Count),
        Percentage = round((Count / Region_total) * 100, 1)
      ) %>%
      arrange(desc(Count))
    
    return(region_table)
  })
)

wader_species_table

#===================================================================
# ANALYSIS 5 - PUBLICATIONS AND JOURNALS
#===================================================================

paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    Year = first(Year),
    
    Source.Title = first(Source.Title),
    
    huntable = ifelse(any(huntable == "yes"), "yes", "no"),
    
    North.America = max(North.America, na.rm = TRUE),
    UK = max(UK, na.rm = TRUE),
    EU_not_UK = max(EU_not_UK, na.rm = TRUE),
    
    .groups = "drop"
  )
#rebuild paperdata to include source title
#edit non-huntable/comparator dataset to exclude duplicates
non_huntable <- paperdata %>% filter(huntable == "no")
huntable <- paperdata %>% filter(huntable == "yes")

# 5a. Clean data, merge German journal name, and count occurrences
journal_counts <- huntable %>%
  filter(!is.na(Source.Title), Source.Title != "") %>%
  mutate(
    Source.Title = str_squish(str_to_title(str_to_lower(Source.Title))),
    Source.Title = ifelse(
      Source.Title == "Zeitschrift Fur Jagdwissenschaft",
      "European Journal Of Wildlife Research",
      Source.Title
    )
  ) %>%
  group_by(Source.Title) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count)) %>%
  mutate(Percentage = round(count / sum(count) * 100, 1))


print(journal_counts)
sum(journal_counts$count)

# 5b. Top 10 journals overall
top_journals <- journal_counts %>% slice_head(n = 10)

# Plot top 10 journals
ggplot(top_journals, aes(x = reorder(Source.Title, count), y = count)) +
  geom_col(color = "black", fill = "cadetblue") +
  coord_flip() +
  theme_classic() +
  labs(
    #title = "Top 10 Journals Publishing Game Research",
    x = "Journal",
    y = "Number of Papers Published") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# 5c. Top journals for non-huntable/comparator species
journal_counts_nh <- non_huntable %>%
  filter(!is.na(`Source.Title`), `Source.Title` != "") %>%
  mutate(Source.Title = ifelse(`Source.Title` == "ZEITSCHRIFT FUR JAGDWISSENSCHAFT",
                               "EUROPEAN JOURNAL OF WILDLIFE RESEARCH", 
                               `Source.Title`)) %>%
  group_by(`Source.Title`) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count)) %>%
  mutate(Percentage = round(count / sum(count) * 100, 1)) 

top_journals_nh <- journal_counts_nh %>% slice_head(n = 10)

total_nh <- sum(journal_counts_nh$count)
top10_count <- sum(top_journals_nh$count)   
top10_percent <- round(top10_count / total_nh * 100, 1)  
cat("Top 10 journals for non-huntable species published", top10_count, 
    "papers, accounting for", top10_percent, "% of the literature.\n")

# 5d. Plot
ggplot(top_journals_nh, aes(x = reorder(`Source.Title`, count), y = count)) +
  geom_col(color = "black", fill = "cadetblue") +
  coord_flip() +
  theme_classic() +
  labs(title = "Top 10 Journals publishing non-game research", 
       x = "Journal", 
       y = "Number of papers published") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# 5e. Compare 3 time blocks
filtered_data_time <- huntable %>%
  filter(!is.na(`Source.Title`), `Source.Title` != "", !is.na(Year)) %>%
  mutate(Source.Title = ifelse(`Source.Title` == "ZEITSCHRIFT FUR JAGDWISSENSCHAFT",
                               "EUROPEAN JOURNAL OF WILDLIFE RESEARCH", 
                               `Source.Title`),
         TimeBlock = case_when(
           Year >= 1975 & Year <= 1990 ~ "1975–1990",
           Year >= 1991 & Year <= 2005 ~ "1991–2005",
           Year >= 2006 & Year <= 2023 ~ "2006–2023",
           TRUE ~ NA_character_)) %>%
  filter(!is.na(TimeBlock))

# 5f. Count by TimeBlock
journal_counts_by_period <- filtered_data_time %>%
  group_by(TimeBlock, `Source.Title`) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(TimeBlock, desc(count)) %>%
  group_by(TimeBlock) %>%
  mutate(Percentage = round(count / sum(count) * 100, 1)) %>%  # Add percentage per time block
  slice_max(order_by = count, n = 10) %>%
  ungroup()

# Add rank within each TimeBlock
top_journals_tb <- journal_counts_by_period %>%
  group_by(TimeBlock) %>%
  arrange(desc(count)) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

# Combine journal name, count, and percentage into a single string
top_journals_tb <- top_journals_tb %>%
  mutate(JournalInfo = paste0(`Source.Title`, " (", count, ", ", Percentage, "%)"))

# Pivot to wide format: one row per rank, columns for each TimeBlock
journal_table <- top_journals_tb %>%
  dplyr::select(TimeBlock, Rank, JournalInfo) %>%
  tidyr:: pivot_wider(names_from = TimeBlock, values_from = JournalInfo) %>%
  dplyr::arrange(Rank)

# View the table
journal_table

# Faceted plot
ggplot(journal_counts_by_period, aes(x = reorder(`Source.Title`, count), y = count, fill = TimeBlock)) +
  geom_col(color = "black") +
  coord_flip() +
  facet_wrap(~TimeBlock, scales = "free_y") +
  theme_classic() +
  labs(title = "Top 10 Journals by Time Period", x = "Journal", y = "Number of Publications") +
  theme(axis.text.x = element_text(size = 9), legend.position = "none")


#===================================================================
# ANALYSIS 6 - KEYWORD USAGE
#===================================================================
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(purrr)
library(gridExtra)

#redefine paperdata
paperdata <- litdata %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    Year = first(Year),
    Source.Title = first(Source.Title),
    huntable = ifelse(any(huntable == "yes"), "yes", "no"),
    
    North.America = max(North.America, na.rm = TRUE),
    UK = max(UK, na.rm = TRUE),
    EU_not_UK = max(EU_not_UK, na.rm = TRUE),
    Author.Keywords = paste(unique(na.omit(Author.Keywords)), collapse = ";"),
    .groups = "drop"
  )

paperdata_h <- paperdata %>%
  filter(huntable == "yes")

# 6a. Define species/terms to exclude
exclude_keywords <- c(
  "Cervus elaphus", "White-tailed deer", "Odocoileus virginianus", "Elk", 
  "Red deer", "Waterfowl", "Deer", "Moose", "Alces alces", "Roe deer", 
  "Mule deer", "Capreolus capreolus", "Odocoileus hemionus", "Anas platyrhynchos", 
  "Canis lupus", "Centrocercus urophasianus", "Mallard", "Colinus virginianus", 
  "Fallow deer", "Alaska", "Ducks", "Birds", "Ungulates", "Ungulate", "Branta canadensis",
  "Wolf", "Cervidae", "Texas", "Greater Sage-Grouse", "Odocoileus-Virginianus", "wild boar", 
  "Sika deer", "Quail"
)
# Normalize exclusion list
exclude_keywords <- str_to_title(exclude_keywords)


# 6b. Define year chunks
year_chunks <- list(
  `1990-2000` = c(1990, 2000),
  `2001-2010` = c(2001, 2010),
  `2011-2024` = c(2011, 2024)
)

# 6c.  Function to process keywords
process_keywords <- function(data, start_year = NULL, end_year = NULL, label = "Overall") {
  
  df <- data
  
  # Filter by year if specified
  if(!is.null(start_year) & !is.null(end_year)) {
    df <- df %>% filter(Year >= start_year, Year <= end_year)
  }
  
  df_keywords <- df %>%
    filter(!is.na(Author.Keywords), Author.Keywords != "") %>%
    mutate(Author.Keywords = str_split(Author.Keywords, ";")) %>%
    unnest(Author.Keywords) %>%
    mutate(Author.Keywords = str_to_title(str_trim(Author.Keywords))) %>%
    filter(!(Author.Keywords %in% exclude_keywords),
           Author.Keywords != "",
           !is.na(Author.Keywords))
  
  # IMPORTANT: denominator = papers (not keyword rows)
  total_papers <- n_distinct(df$UT..Unique.WOS.ID.[!is.na(df$Author.Keywords) & df$Author.Keywords != ""])
  
  keyword_table <- df_keywords %>%
    group_by(Author.Keywords) %>%
    summarise(count = n(), .groups = "drop") %>%   # occurrences of keyword (paper-level rows still OK here)
    mutate(Percentage = round(count / total_papers * 100, 1)) %>%
    arrange(desc(count)) %>%
    slice_head(n = 10)
  
  # Print table
  cat("\nTop keywords for", label, "\n")
  print(keyword_table)
  
  # Plot
  p <- ggplot(keyword_table,
              aes(x = reorder(Author.Keywords, count),
                  y = count,
                  fill = Author.Keywords)) +
    geom_bar(stat = "identity", color = "black") +
    theme_minimal() +
    labs(title = paste("Top Keywords (Excl. Species Names) -", label),
         x = "Keywords", y = "Number of Papers") +
    coord_flip()
  
  list(table = keyword_table, plot = p)
}


# 6d. Overall keywords
overall_keywords <- process_keywords(paperdata_h, label = "Overall")


# 6e. Keywords by time chunks
keyword_results <- imap(year_chunks, function(range, label) {
  process_keywords(paperdata_h, range[1], range[2], label)
})

# 6f. Create table
#Combine keyword name, count, and percentage into a single string per TimeBlock
keyword_results_tb <- map2_dfr(keyword_results, names(year_chunks), function(res, tb) {
  res$table %>%
    mutate(TimeBlock = tb,
           KeywordInfo = paste0(Author.Keywords, " (", count, ", ", Percentage, "%)")) %>%
    mutate(Rank = row_number())  # Add rank within each TimeBlock
})

#  Pivot to wide format: one row per rank, columns for each TimeBlock
keyword_table <- keyword_results_tb %>%
  dplyr::select(TimeBlock, Rank, KeywordInfo) %>%
  tidyr::pivot_wider(names_from = TimeBlock, values_from = KeywordInfo) %>%
  dplyr::arrange(Rank)

# View combined table
keyword_table

# 6g.  Combine plots
library(gridExtra)
grid.arrange(keyword_results[[1]]$plot, keyword_results[[2]]$plot, keyword_results[[3]]$plot, ncol = 3)

# How many papers did this use? - huntable papers with keywords
n_papers_with_keywords <- paperdata_h %>%
  filter(!is.na(Author.Keywords), Author.Keywords != "") %>%
  summarise(n_papers = n_distinct(UT..Unique.WOS.ID.)) %>%
  pull(n_papers)

n_papers_with_keywords


#===================================================================
# ANALYSIS 7 - FUNDERS
#===================================================================

library(dplyr)
library(stringr)
library(purrr)
library(tidyr)
library(stringdist)

# 7.1. Helper Functions

# Escape regex metacharacters safely
escape_regex <- function(x) {
  str_replace_all(x, "([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1")
}

# Make keywords flexible to spacing and punctuation
prepare_keywords <- function(keywords) {
  keywords %>%
    str_to_lower() %>%
    str_squish() %>%
    escape_regex() %>%
    # Allow any amount of whitespace between words
    str_replace_all("\\s+", "\\\\s+") %>%
    # Allow optional spaces after dots (e.g., "U.S." → "U\\.?\\s*S\\.?" to match "U . S .")
    str_replace_all("\\.", "\\\\.?\\s*")
}

# Match keywords (regex-safe) and return matched terms
match_keywords_verbose <- function(text, keywords) {
  # Normalize text
  text <- text %>% 
    str_to_lower() %>%
    str_squish() %>%
    str_replace_all("\\s+", " ")  # Normalize all internal spaces
  
  # Prepare flexible regex keywords
  keywords <- prepare_keywords(keywords)
  
  # Build regex pattern (case-insensitive, word-boundary aware)
  pattern <- paste0("(?i)", paste(keywords, collapse = "|"))
  
  # Extract matches
  matches <- str_extract_all(text, pattern)[[1]]
  
  if (length(matches) > 0) {
    return(unique(matches))
  } else {
    return(character(0))
  }
}

# Classify a single funder with debug info
classify_funder_verbose <- function(funder_text) {
  if (is.na(funder_text) || str_trim(funder_text) == "") {
    return(tibble(
      Academic = 0, Government = 0,
      Industry_Corporate = 0, NGO_Philanthropic = 0,
      Other_Unclassified = 1,
      Matched_Keywords = "",
      Debug_Matched_Keywords = ""
    ))
  }
  
  # Perform matching across all keyword categories
  matches <- list(
    Academic = match_keywords_verbose(funder_text, academic_keywords),
    Government = match_keywords_verbose(funder_text, government_keywords),
    Industry_Corporate = match_keywords_verbose(funder_text, industry_keywords),
    NGO_Philanthropic = match_keywords_verbose(funder_text, ngo_philanthropic_keywords)
  )
  
  # Create binary flags (1 if any match)
  flags <- map_int(matches, ~ as.integer(length(.x) > 0))
  other <- as.integer(sum(flags) == 0)
  
  # Combine all matched terms
  matched_terms <- unlist(matches)
  matched_terms <- if (length(matched_terms) == 0) "" else paste(unique(matched_terms), collapse = "; ")
  
  # Debug info: show which category matched which terms
  debug_terms <- imap(matches, ~ if (length(.x) > 0) paste0(.y, ": ", paste(.x, collapse = ", ")) else NULL)
  debug_terms <- paste(unlist(debug_terms), collapse = "; ")
  
  tibble(
    Academic = flags["Academic"],
    Government = flags["Government"],
    Industry_Corporate = flags["Industry_Corporate"],
    NGO_Philanthropic = flags["NGO_Philanthropic"],
    Other_Unclassified = other,
    Matched_Keywords = matched_terms,
    Debug_Matched_Keywords = debug_terms
  )
}

# Helper to reorder and deduplicate
refine_keywords <- function(keywords) {
  keywords %>%
    unique() %>%                       # remove duplicates
    .[order(nchar(.), decreasing = TRUE)]  # sort by length (longest first)
}

# 7.2. Define keyword lists

academic_keywords <- c(
  "Natural Sciences and Engineering Research Council of Canada",
  "natural sciences? and engineering research council( of canada)?",
  "University of Saskatchewan",  "Research Council",  "Research Foundation",
  "Research Institute",  "Research and Innovation",  "Science Foundation",
  "Academy of Sciences",  "Royal Society",  "Royal Academy",  "Research Centre",
  "Research Center",  "Research Unit", "Scholarship",
  "College of",  "School of",  "Faculty of",  "Department of",  "Centre for", "Centres for",
  "Medical Center",  "Laboratory",  "Hospital",  "Polytechnic",
  "University",  "Univ\\.", "Universitet", "Academy",  "College",  "Institute",  "School",
  "Faculty",  "Academia",  "Institut",  "Universität",
  "CNRS",   "Max Planck",  "CSIC",  "INRAE", "Oxford",
  "Cambridge",  "ANU", "NWO",  "NSERC",  "DFG",  "BBSRC",
  "NIHR",  "MRC",  "EPSRC",  "NERC",  "Universidad",  "Universita",
  "PhD", "Fellowship", "Postgraduate", "Canada Research Chair",
  "Centre d'etudes nordiques", "CERCA", "CONACYT", "Deutsche Forschungsgemeinschaft",
  "Direct For Education and Human Resources", "Juan de la Cierva", "Leverhulme", "Marie Curie",
  "Norges Forskningsrad", "North Pacific Research Board", "Northern Scientific Training Program",
  "Engkvists stiftelser", "PrioNet", "Professorship", "UCLM", "Universite", "Universiti", "VetAgro Sup",
  "China Biodiversity Observation Network", "Sino BON", "Experiment Station", "Projekt DEAL"
  
)

government_keywords <- c(
  "U\\.S\\. Fish and Wildlife Service",
  "U\\.S\\. Geological Survey",  "Bureau of Land Management",
  "Canadian Wildlife Service",  "National Park Service",
  "Department of Natural Resources",  "Parks Canada",
  "Environment Canada",  "Environment and Climate Change Canada",
  "Swedish Environmental Protection Agency",  "Direct For Biological Sciences", 
  "Polar Continental Shelf Project",     "Administration",  "Federal",  
  "Government",  "Gov\\.",    "Dept\\.",  "Department",  "Ministry",  "Ministère",
  "Agency",  "Agence",  "Bureau",  "Commission", "Agencia", "Agenzia",
  "Office",  "Secretariat",  "Directorate",    "Secretaría",  "Service",  
  "Division",  "State",    "National",  "Provincial",  "Regional",  "Territory",
  "Fish and Wildlife",  "Fish and Parks", "Game and Fish",  
  "Environmental Biology",  "Geological Survey",  "Geological",  
  "Natural England", "Scottish Natural Heritage",  "fish and wildlife( service)?",  
  "u\\.?s\\.? fish and wildlife service",  "us fish and wildlife service",  
  "u\\.?s\\.? geological survey",  "us geological survey",  
  "(us |u\\.?s\\. )?bureau of land management",
  "U\\.?S\\.?( |\\.)? Fish and Wildlife Service",
  "U\\.?S\\.?( |\\.)? Geological Survey", "European Commission",  "FP7",  "FP8",
  "UNESCO",  "WHO",  "World Health Organization",  "OECD",  "World Bank",  
  "IAEA",  "NATO",    "UNICEF",    "Convention on Biological Diversity",  "UNDP",
  "World Food Programme",    "Gavi",  "CITES",  "World Meteorological Organization",
  "USFWS",    "NIH",  "NSF",  "DEFRA",  "EPA",  "USDA",  "NOAA",  "DOE",  "DFID",
  "ANSES",  "APHIS",  "AFOSR",  "ArcticNet", "Arkansas", "CAAS", "California", 
  "CAPES", "China Agriculture Research System",  "City of", "CNPq", "Colorado ",
  "Kansas", "Conseil", "Consejeria", "County", "DEEResearch",  "Yukon", "TB-STEP",
  "European Community", "FEDER", "FORMAS", "Generalitat de Catalunya",  "Genome", 
  "JCCM", "JNCC", "Joint Fire Science Program", "JSPS", "Junta", "Manitoba",
  "municipality", "NASA", "Natural Resources Canada", "NatureScot", "Naturvardsverket",  
  "Wildlife and Parks",  "NAWCA", "Nunavut", "ONCFS", "Parques Nacionales", 
  "Polar Continental Shelf Program",  "SNH", "Ministerio", "Board of Agriculture",
  "USAID", "USGS", "Animal Damage",  "Ministere",  "Ministère des","Div Of", 
  "Division",  "State Department", "CDFW", "WGFD", "BLM", "Polar Knowledge Canada",
  "Wildlife and Sport Fish Restoration", "Pittman[- ]Robertson",
  "Landscape Conservation Initiative", "Flyway Council"
)

industry_keywords <- c(
  "Ltd", "Corp", "Corporation", "Company", "PLC", "Co\\.",
  "Enterprises", "Industries", "Consulting",
  "Pharma", "Biotech", "Roche", "Novartis", "Pfizer", "Bayer", "Sanofi",
  "Johnson & Johnson", "GlaxoSmithKline", "Merck", "ABB", "Shell", "BP",
  "Arup", "AECOM", "Exxon", "Chevron", "Dow", "BASF", "Petroleum", "ConocoPhillips",
  "Energy", "Horizon Wind Energy", "Renewables", "Oil", "Newmont Boddington Gold",  
  "Nord Stream", "Oil Sands", "Power", "mining", "SC Johnson" 
  
)

ngo_philanthropic_keywords <- c(
  "National Fish and Wildlife Foundation", "Rocky Mountain Elk Foundation",
  "Alberta Conservation Association", "Ducks Unlimited Canada",
  "Safari Club International", "Habitat for Humanity", "Pheasants Forever",
  "National Audubon Society", "Wildlife Conservation Society",
  "Environmental Defense Fund", "Friends of the Earth",  "Trust for Nature",
  "Nature Conservancy", "Conservation Fund",  "WWF", "IUCN", "Greenpeace", 
  "BirdLife",  "Wellcome", "Gates", "Rockefeller", "Carnegie",  "MacArthur",
  "Howard Hughes", "Templeton",  "Foundation", "Charity", "Trust", "Fund",
  "Philanthropy", "Endowment", "Society", "Association", "Fondazione",
  "Federation", "Union", "NGO", "Non[- ]?profit",  
  "rocky mountain( elk)? foundation", "ducks unlimited( canada)?",
  "Ducks", "Safari", "IUCN", "Museum", "Memorial", "Grant", "Goose", "Sage-Grouse",
  "Bird Studies", "Black Duck", "Elk Initiative", "Hunt Club", "Hunting Club", 
  "Bowhunters","Chukar", "Delta Waterfowl", "Trappers", "Faunafonds", 
  "Fondation de la faune du Quebec","Friends of", "Cooperative", "Turkeys", 
  "Naturfond", "Kempestiftelserna", "Kolmardens insamlingsstiftelse",
  "Koninklijke Nederlandse Jagers Vereniging", "Brant", "Quail", "Panthera", 
  "Pope", "RSPB", "Redwoods", "Sigma Xi","Societas pro Fauna et Flora Fennica", 
  "Lili Lamms", "Tall Timbers", "Wildlife Habitat Canada","Big Game License", 
  "Yellowstone Forever", "Boone and Crockett Club", "Long Point Waterfowl", 
  "Joint Venture", "Rainwater Basin", "Stiftelse", "Marie[- ]Claire Cronstedt", 
  "Wildlife Restoration"
)


academic_keywords <- refine_keywords(academic_keywords)
government_keywords <- refine_keywords(government_keywords)
industry_keywords <- refine_keywords(industry_keywords)
ngo_philanthropic_keywords <- refine_keywords(ngo_philanthropic_keywords)



# 7.3. LOAD DATA

paperdata <- litdata %>%
  filter(huntable == "yes") %>%
  group_by(UT..Unique.WOS.ID.) %>%
  summarise(
    UT = first(UT..Unique.WOS.ID.),
    Year = first(Year),
    
    North.America = max(North.America, na.rm = TRUE),
    UK = max(UK, na.rm = TRUE),
    EU_not_UK = max(EU_not_UK, na.rm = TRUE),
    
    Funding.Orgs = paste(na.omit(Funding.Orgs), collapse = ";"),
    .groups = "drop"
  ) %>%
  mutate(
    Region = case_when(
      UK == 1 ~ "UK",
      North.America == 1 ~ "North America",
      EU_not_UK == 1 ~ "Europe",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Region))

#how many papers did we have funding data for
funding_availability <- paperdata %>%
  summarise(
    total_papers = n(),
    papers_with_funding_field = sum(
      !is.na(Funding.Orgs) &
        Funding.Orgs != "" &
        str_detect(Funding.Orgs, "[A-Za-z0-9]")
    )
  ) %>%
  mutate(
    percent_with_funding = papers_with_funding_field / total_papers * 100
  )

funding_availability


funding_papers <- paperdata %>%
  mutate(
    has_funding = !is.na(Funding.Orgs) &
      Funding.Orgs != "" &
      str_detect(Funding.Orgs, "[A-Za-z0-9]")
  ) %>%
  filter(has_funding)


# 7.4. EXPAND TO FUNDERS (PAPER × FUNDER)

df_funders <- funding_papers %>%
  mutate(funder = str_split(Funding.Orgs, ";")) %>%
  unnest(funder) %>%
  mutate(funder = str_squish(funder)) %>%
  filter(funder != "")
#now only includes papers with funders and no empty records

# 7.5.  Apply Classification with Debug Info

df_funders_classified <- df_funders %>%
  rowwise() %>%
  mutate(class = list(classify_funder_verbose(funder))) %>%
  unnest_wider(class) %>%
  ungroup()

# 7.6. PAPER-LEVEL COLLAPSE

paper_flags <- df_funders_classified %>%
  group_by(UT) %>%
  summarise(
    Academic = as.integer(any(Academic == 1)),
    Government = as.integer(any(Government == 1)),
    Industry = as.integer(any(Industry_Corporate == 1)),
    NGO = as.integer(any(NGO_Philanthropic == 1)),
    Other = as.integer(any(Other_Unclassified == 1)),
    .groups = "drop"
  ) %>%
  left_join(funding_papers %>% dplyr::select(UT, Region, Year), by = "UT")

paper_flags_time <- paper_flags %>%
  mutate(
    Time_Block = case_when(
      Year >= 1990 & Year <= 2000 ~ "1990–2000",
      Year >= 2001 & Year <= 2010 ~ "2001–2010",
      Year >= 2011 & Year <= 2024 ~ "2011–2024",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Time_Block))

# 7.7. PAPER-LEVEL DISTRIBUTION

paper_summary1 <- paper_flags %>%
  pivot_longer(
    cols = c(Academic, Government, Industry, NGO, Other),
    names_to = "Category",
    values_to = "Flag"
  ) %>%
  filter(Flag == 1) %>%
  count(Category, name = "Num_Papers") %>%
  mutate(
    Percent = Num_Papers / n_distinct(paper_flags$UT) * 100
  )

paper_summary1


# 7.8  MULTI-CATEGORY PAPERS

multi_category <- paper_flags %>%
  mutate(
    categories = pmap_chr(
      list(Academic, Government, Industry, NGO, Other),
      function(a, g, i, n, o) {
        paste(c(
          if (a == 1) "Academic",
          if (g == 1) "Government",
          if (i == 1) "Industry",
          if (n == 1) "NGO",
          if (o == 1) "Other"
        ), collapse = "|")
      }
    ), categories = ifelse(categories == "", "None", categories)
  ) %>%
  count(categories) %>%
  mutate(Percent = n / sum(n) * 100)

multi_category

collaboration_summary <- paper_flags %>%
  mutate(
    n_categories = Academic + Government + Industry + NGO + Other,
    funding_type = case_when(
      n_categories == 0 ~ "No classified funding",
      n_categories == 1 ~ "Single funder category",
      n_categories > 1 ~ "Multiple funder categories"
    )
  ) %>%
  filter(funding_type != "No classified funding") %>%
  count(funding_type, name = "n") %>%
  mutate(
    Percent = n / sum(n) * 100
  )

collaboration_summary

# 7.9. TOP FUNDERS

top_funders <- df_funders_classified %>%
  pivot_longer(
    cols = c(Academic, Government, Industry_Corporate, NGO_Philanthropic, Other_Unclassified),
    names_to = "Category",
    values_to = "Flag"
  ) %>%
  filter(Flag == 1) %>%
  count(Category, funder, sort = TRUE) %>%
  group_by(Category) %>%
  slice_head(n = 10) %>%
  ungroup()

top_funders


# 7.10. plot

ggplot(paper_summary1, aes(x = Category, y = Percent, fill = Category)) +
  geom_col(show.legend = FALSE) +
  labs(
    title = "Distribution of Funding Categories Across Papers",
    x = "Funding Category",
    y = "Percent of Papers"
  ) +
  theme_classic()



# 7.11 regional analysis

# Expand each unique paper into its associated regions
paper_regions <- paperdata %>%
  dplyr::select(UT, UK, North.America, EU_not_UK) %>%
  pivot_longer(
    cols = c(UK, North.America, EU_not_UK),
    names_to = "Region",
    values_to = "Region_Flag"
  ) %>%
  filter(Region_Flag == 1) %>%
  mutate(
    Region = recode(
      Region,
      "EU_not_UK" = "Europe",
      "North.America" = "North America"
    )
  ) %>%
  dplyr::select(UT, Region)

# Join regional records to the existing paper-level funding classifications
# A paper can now appear in more than one region
paper_flags_regional <- paper_flags %>%
  dplyr::select(-Region) %>%
  inner_join(paper_regions, by = "UT")

# Calculate the number of unique papers in each region
region_totals <- paper_flags_regional %>%
  group_by(Region) %>%
  summarise(
    Total_Papers = n_distinct(UT),
    .groups = "drop"
  )

# Calculate funding category prevalence within each region
regional_paper_summary <- paper_flags_regional %>%
  pivot_longer(
    cols = c(Academic, Government, Industry, NGO, Other),
    names_to = "Category",
    values_to = "Flag"
  ) %>%
  group_by(Region, Category) %>%
  summarise(
    Num_Papers = sum(Flag, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(region_totals, by = "Region") %>%
  mutate(
    Percent = Num_Papers / Total_Papers * 100
  )

regional_paper_summary


cb_palette <- c(
  "Government" = "#0072B2",  # blue
  "Academic"   = "#E69F00",  # orange
  "NGO"        = "#009E73",  # green
  "Industry"   = "#D55E00",  # vermillion
  "Other"      = "#999999"   # grey
)


# plot regional
ggplot(regional_paper_summary,
       aes(x = Region, y = Percent, fill = Category)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = cb_palette) +
  scale_y_continuous() +
  theme_classic() +
  labs(
    x = "Region",
    y = "Percentage of Papers",
    fill = "Funding Category"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )



# 7.12. Funding over different time blocks

paper_time_long <- paper_flags_time %>%
  pivot_longer(
    cols = c(Academic, Government, Industry, NGO, Other),
    names_to = "Category",
    values_to = "Flag"
  ) %>%
  filter(Flag == 1)

# total papers per time block
time_totals <- paper_flags_time %>%
  group_by(Time_Block) %>%
  summarise(
    Total_Papers = n_distinct(UT),
    .groups = "drop"
  )

# paper-level counts per category per time block
paper_time_summary <- paper_time_long %>%
  group_by(Time_Block, Category) %>%
  summarise(
    n = n_distinct(UT),
    .groups = "drop"
  ) %>%
  left_join(time_totals, by = "Time_Block") %>%
  mutate(
    Percent = n / Total_Papers * 100
  )

# wide table (same format as before)
paper_time_table <- paper_time_summary %>%
  mutate(
    cell = paste0(
      round(Percent, 1), "% (", format(n, big.mark = ","), ")"
    )
  ) %>%
  dplyr::select(Time_Block, Category, cell) %>%
  pivot_wider(
    names_from = Time_Block,
    values_from = cell
  ) %>%
  arrange(factor(Category, levels = c("Government", "Academic", "NGO", "Industry", "Other")))

paper_time_table



# 7.13. Robustness Check: Unclassified Funders

#Samples ~10% of  papers and computes  proportion of funders that remain unclassified.
#Repeats 100 times w/ replacement to give a bootstrap estimate of the mean, SD, and 95% CI

set.seed(123)

# Use paper-level dataset
df_papers <- paperdata %>%
  filter(!is.na(Funding.Orgs) & Funding.Orgs != "")

# Helper: compute unclassified proportion from a paper sample
calculate_unclassified <- function(df_sample) {
  
  df_sample %>%
    mutate(Funding.Orgs = str_split(Funding.Orgs, ";")) %>%
    mutate(Funding.Orgs = map(Funding.Orgs, ~ unique(str_squish(.x)))) %>%
    unnest(Funding.Orgs) %>%
    mutate(Funding.Orgs = str_squish(Funding.Orgs)) %>%
    filter(Funding.Orgs != "") %>%
    
    # classify using your existing system
    rowwise() %>%
    mutate(class = list(classify_funder_verbose(Funding.Orgs))) %>%
    unnest_wider(class) %>%
    ungroup() %>%
    
    summarise(
      total_funders = n(),
      unclassified_funders = sum(Other_Unclassified),
      prop_unclassified = unclassified_funders / total_funders
    ) %>%
    pull(prop_unclassified)
}

# 10% paper sample
sample_size <- ceiling(0.1 * nrow(df_papers))

sample_prop <- calculate_unclassified(
  df_papers %>% sample_n(sample_size)
)

cat("Proportion unclassified in 10% sample:",
    round(sample_prop, 3), "\n")

# bootstrap (paper-level resampling)
n_resamples <- 100

bootstrap_props <- map_dbl(1:n_resamples, ~ {
  df_sample <- df_papers %>% sample_n(sample_size, replace = TRUE)
  calculate_unclassified(df_sample)
})

bootstrap_summary <- tibble(
  mean_unclassified = mean(bootstrap_props),
  sd_unclassified   = sd(bootstrap_props),
  ci_lower          = quantile(bootstrap_props, 0.025),
  ci_upper          = quantile(bootstrap_props, 0.975)
)

bootstrap_summary

ggplot(tibble(prop = bootstrap_props), aes(x = prop)) +
  geom_histogram(binwidth = 0.005, fill = "steelblue", color = "white") +
  labs(
    title = "Bootstrap Distribution: Unclassified Funders",
    x = "Proportion Unclassified",
    y = "Frequency"
  ) +
  theme_minimal()

