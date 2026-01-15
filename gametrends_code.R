#R Notebook: Game Trends Literature Analysis
# Purpose: analysis of trends in Web Of Science Journal articles on huntable and non-huntable species"


# Housekeeping ####

#Load necessary libraries
library(dplyr)
library(ggplot2)
library(tidyverse)
library(mgcv)
library(emmeans) # for marginal means / contrasts
library(MASS) # for glm.nb
library(forecast)
library(scales)
library(purrr)
library(gridExtra)
library(tidyr)
library(forcats)
library(patchwork)


data <- read.csv("gametrends.csv")


# Data cleaning ####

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


# CLEANED DATA LOAD IN ####
# NOTE: cleaned data was saved out and reloaded to ensure analyses used reproducable version of data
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

# Print the summary statistics
print(summary_statistics)

# Create separate huntable v non-huntable datasets ####

#Subset data to look at huntable/non-huntable species only
# Filter rows where 'huntable' is 'yes'
filtered_data <- litdata %>% filter(huntable == "yes")

non_huntable<-litdata%>%filter(huntable=="no")


#===================================================================
# ANALYSIS 1a - Paper trends over time in 3 Regions ####

# 1a. Calculate prop of huntable species papers per region per year
proportion_df <- litdata %>%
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
    se_proportion = sd(proportion_huntable, na.rm = TRUE) / sqrt(n()),  # Standard error
    .groups = 'drop'
  )

# Print the resulting dataframe with average proportions and standard error
print(average_proportion_df)


# 1b. Test for significance

#ANOVA 
anova_result <- aov(proportion_huntable ~ region, data = proportion_df)
summary(anova_result) #significant - do post hoc test

# Follow-up post-hoc test if ANOVA is significant
# perform pairwise comparisons between regions
TukeyHSD(anova_result)

##GLM - #Look at changes in proportion huntable over time by region

glm_model <- glm(proportion_huntable ~ region +region*Year, 
                 data = proportion_df, 
                 family = binomial(link = "logit"),
                 weights = total_papers) 

summary(glm_model)

#### 1c. Regional Trend Analysis (Testing if Yearly Slopes Differ from Zero)

# Extracting the trend estimates and SEs
emtrends_results <- emtrends(glm_model, ~ region, var = "Year")
trend_estimates <- summary(emtrends_results)


# Calculate Z-scores and p-values manually
trend_estimates <- as.data.frame(trend_estimates)
trend_estimates$z_value <- trend_estimates$Year.trend / trend_estimates$SE
trend_estimates$p_value <- 2 * pnorm(-abs(trend_estimates$z_value))

# Display the updated results with p-values
print(trend_estimates)


# 1d. Plot raw data - EXCLUDE 

# Reorder factor levels if needed
proportion_df$region <- factor(proportion_df$region, levels = c("North.America", "EU_not_UK", "UK"))

# Create the plot
plot_props <- ggplot(proportion_df, aes(x = Year, y = proportion_huntable, color = region, shape = region)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  scale_color_manual(values = c("North.America" = "#0072B2", 
                                "EU_not_UK" = "#009E73", 
                                "UK" = "#D55E00"), 
                     labels = c("N. America", "Europe (excl. UK)", "UK")) +
  scale_shape_manual(values = c("North.America" = 16, 
                                "EU_not_UK" = 15, 
                                "UK" = 17), 
                     labels = c("N. America", "Europe (excl. UK)", "UK")) +
  labs(
    x = "Year",
    y = "Proportion of Huntable Papers"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )


#ggsave("plotprops.jpg",plot_props)
plot_props


#1e. PLOT PREDICTED DATA
# Add fitted values (on response scale) to your data
proportion_df$predicted <- predict(glm_model, type = "response")
proportion_df$region <- factor(proportion_df$region, levels = c("North.America", "EU_not_UK", "UK"))

# Plot with predicted lines from GLM
plotA1 <- ggplot(proportion_df, aes(x = Year, y = proportion_huntable, color = region, shape = region)) +
  geom_point(size = 3) +
  geom_line(aes(y = predicted), linewidth = 1) +
  scale_color_manual(values = c("North.America" = "#0072B2", 
                                "EU_not_UK" = "#009E73", 
                                "UK" = "#D55E00"),
                     labels = c("N. America", "Europe (excl. UK)", "UK")) +
  scale_shape_manual(values = c("North.America" = 16, 
                                "EU_not_UK" = 15, 
                                "UK" = 17),
                     labels = c("N. America", "Europe (excl. UK)", "UK")) +
  labs(
    x = "Year",
    y = "Proportion of Papers on Huntable Species"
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

plotA1

# ANALYSIS 1b - EXPLORATION: WHY HAS EU TREND INCREASED? - HAS SPECIES FOCUS CHANGED? ####
data<-filtered_data
# Year ranges
year_chunks <- list(
  `1975-1990` = c(1975, 1990),
  `1991-2005` = c(1991, 2005),
  `2006-2024` = c(2006, 2024)
)

# Species of interest (EU only)
deer_species_of_interest_eu <- c("Chinese water deer", "Fallow deer", "Muntjac deer", 
                                 "Red deer", "Roe deer", "Sika deer", "Moose", "Elk", "White-tailed deer")

game_species_of_interest_eu <- c("Barbary partridge", "Capercaillie", "Common pheasant", "Common quail",
                                 "Grey partridge", "Hazel grouse", "Red-legged partridge",
                                 "Red grouse", "Rock Ptarmigan", "Willow Grouse")

duck_species_of_interest_eu <- c("Common eider", "Common goldeneye", "Common pochard", "Eurasian teal",
                                 "Eurasian wigeon", "Gadwall", "Garganey", "Greater scaup",
                                 "King eider", "Mallard", "Tufted duck", "Spectacled eider",
                                 "Stellar's eider")

# Function to process and plot top 10 species by time chunk for EU only
process_top_species_eu <- function(data, start_year, end_year, label) {
  
  # Filter data
  filtered <- data %>%
    filter(
      Year >= start_year,
      Year <= end_year,
      EU_not_UK == 1,
      UK == 0,
      North.America == 0,
      Group %in% c("Deer", "Gamebird", "Duck", "Wader", "Goose"),
      Species %in% c(deer_species_of_interest_eu,
                     game_species_of_interest_eu,
                     duck_species_of_interest_eu)
    )
  
  # Count and calculate % of publications
  species_counts <- filtered %>%
    group_by(Species) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count)) %>%
    slice_head(n = 10) %>%
    mutate(percentage = (count / sum(count)) * 100)
  
  # Print table
  print(paste("Top species in EU for", label))
  print(species_counts)
  
  # Plot
  plot <- ggplot(species_counts, aes(x = reorder(Species, -count), y = percentage)) +
    geom_bar(stat = "identity", fill = "red4", color = "black") +
    theme_classic() +
    labs(title = paste("Top 10 Game Species in EU (", label, ")"),
         x = "Species",
         y = "Percentage of Publications") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
  
  return(plot)
}

# Run the function for each time chunk
top_species_plots <- imap(year_chunks, function(range, label) {
  process_top_species_eu(filtered_data, range[1], range[2], label)
})

# Plot all three on same row
grid.arrange(top_species_plots[[1]], top_species_plots[[2]], top_species_plots[[3]], ncol = 3)





# ANALYSIS 1b - EXPLORATION: WHY HAS UK TREND NOT CHANGED - HAS SPECIES FOCUS ALSO CHANGED? ####

# Time blocks
year_chunks <- list(
  `1975-1990` = c(1975, 1990),
  `1991-2005` = c(1991, 2005),
  `2006-2024` = c(2006, 2024)
)

# UK species of interest
deer_species_of_interest_uk <- c("Chinese water deer", "Fallow deer", "Muntjac deer", 
                                 "Red deer", "Roe deer", "Sika deer")

game_species_of_interest_uk <- c("Black grouse", "Capercaillie", "Common pheasant", 
                                 "Grey partridge", "Red Grouse", "Red-legged partridge", "Rock Ptarmigan")

duck_species_of_interest_uk <- c("Common eider", "Common goldeneye", "Common pochard", "Eurasian teal",
                                 "Eurasian wigeon", "Gadwall", "Garganey", "Greater scaup",
                                 "King eider", "Mallard", "Tufted duck", "Spectacled eider",
                                 "Stellar's eider")

# Function for UK top species trends
process_top_species_uk <- function(data, start_year, end_year, label) {
  
  filtered <- data %>%
    filter(
      Year >= start_year,
      Year <= end_year,
      UK == 1,
      EU_not_UK == 0,
      North.America == 0,
      Group %in% c("Deer", "Gamebird", "Duck", "Wader", "Goose"),
      Species %in% c(deer_species_of_interest_uk,
                     game_species_of_interest_uk,
                     duck_species_of_interest_uk)
    )
  
  # Count and calculate %
  species_counts <- filtered %>%
    group_by(Species) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count)) %>%
    slice_head(n = 10) %>%
    mutate(percentage = (count / sum(count)) * 100)
  
  # Display table
  print(paste("Top species in UK for", label))
  print(species_counts)
  
  # Plot
  plot <- ggplot(species_counts, aes(x = reorder(Species, -count), y = percentage)) +
    geom_bar(stat = "identity", fill = "steelblue", color = "black") +
    theme_classic() +
    labs(title = paste("Top 10 Game Species in UK (", label, ")"),
         x = "Species",
         y = "Percentage of Publications") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
  
  return(plot)
}

# Run over all time blocks
top_species_plots_uk <- imap(year_chunks, function(range, label) {
  process_top_species_uk(filtered_data, range[1], range[2], label)
})

# Display plots side by side
grid.arrange(top_species_plots_uk[[1]], top_species_plots_uk[[2]], top_species_plots_uk[[3]], ncol = 3)


# ANALYSIS 1b - EXPLORATION: WHY HAS US TREND DECLINED - HAS SPECIES FOCUS ALSO CHANGED? ####

# Define time blocks
year_chunks <- list(
  `1975-1990` = c(1975, 1990),
  `1991-2005` = c(1991, 2005),
  `2006-2024` = c(2006, 2024)
)

# Define species of interest for the US
deer_species_of_interest_us <- c("White-tailed deer", "Mule deer", "Elk", "Moose", "Red deer", "Sika deer")

game_species_of_interest_us <- c("Bobwhite quail", "California quail", "Dusky grouse", "Gambel's quail", 
                                 "Mearn's quail", "Mountain quail", "Prairie chicken", "Ruffed grouse", 
                                 "Sage grouse", "Scaled quail", "Sharp-tailed grouse", "Wild turkey")

duck_species_of_interest_us <- c("American teal", "American wigeon", "Black duck", "Blue-winged teal",
                                 "Bufflehead", "Canvasback", "Common goldeneye", "Gadwall",
                                 "Greater scaup", "King eider", "Lesser scaup", "Mallard",
                                 "Mexican duck", "Mottled duck", "Northern pintail", "Redhead",
                                 "Ring-necked duck", "Shoveler", "Spectacled eider", "Stellar's eider",
                                 "Wood duck")

# Function to generate top US species plots per time block
process_top_species_us <- function(data, start_year, end_year, label) {
  
  filtered <- data %>%
    filter(
      Year >= start_year,
      Year <= end_year,
      North.America == 1,
      UK == 0,
      EU_not_UK == 0,
      Group %in% c("Deer", "Gamebird", "Duck", "Wader", "Goose"),
      Species %in% c(deer_species_of_interest_us,
                     game_species_of_interest_us,
                     duck_species_of_interest_us)
    )
  
  # Count and calculate %
  species_counts <- filtered %>%
    group_by(Species) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count)) %>%
    slice_head(n = 10) %>%
    mutate(percentage = (count / sum(count)) * 100)
  
  # Print the table
  print(paste("Top species in US for", label))
  print(species_counts)
  
  # Plot
  plot <- ggplot(species_counts, aes(x = reorder(Species, -count), y = percentage)) +
    geom_bar(stat = "identity", fill = "darkgreen", color = "black") +
    theme_classic() +
    labs(title = paste("Top 10 Game Species in US (", label, ")"),
         x = "Species",
         y = "Percentage of Publications") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
  
  return(plot)
}

# Generate plots for all US time chunks
top_species_plots_us <- imap(year_chunks, function(range, label) {
  process_top_species_us(filtered_data, range[1], range[2], label)
})

# Display all plots side by side
grid.arrange(top_species_plots_us[[1]], top_species_plots_us[[2]], top_species_plots_us[[3]], ncol = 3)


#===================================================================
# ANALYSIS 2 - Paper citation rates (normalized by paper age) ####

# 2a. Create normalized citations per year
litdata <- litdata %>%
  mutate(
    paper_age = 2025 - Year + 1,  # adjust as needed for last year of dataset
    citations_per_year = Cited.Reference.Count / paper_age
  )

# 2b. Reshape to long format by region
litdata_long <- litdata %>%
  pivot_longer(
    cols = c(North.America, EU_not_UK, UK),
    names_to = "region",
    values_to = "has_author"
  ) %>%
  filter(has_author == 1) %>%
  dplyr::select(-has_author)


# 2c. Summarize normalized citations
citation_summary <- litdata_long %>%
  group_by(region, huntable) %>%
  summarise(
    mean_citations = mean(citations_per_year, na.rm = TRUE),
    se_citations   = sd(citations_per_year, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(region = factor(region, levels = c("North.America", "EU_not_UK", "UK")))

# View summary
citation_summary


# 2d.  Negative Binomial with an offset fo paper age
nb_model <- glm.nb(
  Cited.Reference.Count ~ region * huntable + offset(log(paper_age)),
  data = litdata_long)

summary(nb_model)


# 2e. Estimated marginal means & pairwise comparisons
emm_results <- emmeans(
  nb_model,
  ~ huntable | region,
  at = list(paper_age = 1),  # <-- force per-year rate
  type = "response"
)

emm_results

pairwise_comparisons <- contrast(
  emm_results,
  method = "pairwise",
  ratio = TRUE        # ensures interpretation as rate ratios
)
summary(pairwise_comparisons, infer = TRUE)

# 2f. Plot normalized citations per paper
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
    relative_diff = (yes - no) / no * 100  # % change relative to non-huntable
  )
#===================================================================
# ANALYSIS 3 - Compare proportion of publications on species groups in each region ####

#  Reshape data to long format and relabel regions 
long_data <- filtered_data %>%
  pivot_longer(cols = c(North.America, EU_not_UK, UK), 
               names_to = "Region", 
               values_to = "Presence") %>%
  filter(Presence == 1) %>%  # Keep only species present in a region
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
  mutate(proportion = count / sum(count))  # proportion within each region


# 3a - Bar plot of species groups per region

Analysis1_plot1 <- ggplot(region_proportions, aes(x = Region, y = proportion, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  theme_classic() +
  labs(       x = "Region", 
       y = "Proportion of Papers", 
       fill = "Species Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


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


# 3c - Annotate significant differences on the plot

# Add a column to mark significant comparisons (p < 0.05)
sig_results <- all_results %>%
  filter(!is.na(p_value) & p_value < 0.05) %>%
  mutate(label = "*")  # or use actual p-values if desired

# You could annotate on top of bars using geom_text() in Analysis1_plot1 if desired
# Example:
# Analysis1_plot1 + 
#   geom_text(data = sig_results, aes(x = Region1, y = prop1/100, label = label), 
#             position = position_dodge(width = 0.8), vjust = -0.5)

#===================================================================
# ANALYSIS 4 - DEER COMPARISON BY REGION (WITH REGION-SPECIFIC SPECIES) ####

# --- 1. Define species of interest per region ---
deer_species_of_interest <- list(
  UK = c("Chinese water deer", "Fallow deer", "Muntjac deer", "Red deer", "Roe deer", "Sika deer"),
  US = c("White-tailed deer", "Mule deer", "Elk", "Moose", "Red deer", "Sika deer"),
  EU = c("Chinese water deer", "Fallow deer", "Muntjac deer", "Red deer", "Roe deer", 
         "Sika deer", "Moose", "Elk", "White-tailed deer")
)

# --- 2.  Filter data by region and species of interest ---
deer_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, Group == "Deer", Species %in% deer_species_of_interest$UK),
  US = filtered_data %>% filter(North.America == 1, Group == "Deer", Species %in% deer_species_of_interest$US),
  EU = filtered_data %>% filter(EU_not_UK == 1, Group == "Deer", Species %in% deer_species_of_interest$EU)
)

# --- 3. Function to create summary table and plot per region (Top 10 species only)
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
         y = "Percentage of Publications")
  
  return(plot)
}


# 4--- Function to create a plot per region ---
create_species_plot <- function(df, fill_color) {

  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 1))

  ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of Publications"
    )
}

region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# --- Generate plots per region ---
plots <- Map(
  function(df, region) {
    create_species_plot(df, region_colors[[region]])
  },
  deer_data_regions,
  names(deer_data_regions)
)

# 5. Combine with patchwork and panel labels ---
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left
    plot.tag = element_text(face = "bold", size = 12)
  )


# ANALYSIS 4 - GAMEBIRD COMPARISON BY REGION (WITH REGION-SPECIFIC SPECIES) ####

# --- 1. Define species-of-interest per region ---
game_species_of_interest <- list(
  UK = c("Black grouse", "Capercaillie", "Common pheasant", 
         "Grey partridge", "Red Grouse", "Red-legged partridge", "Rock Ptarmigan"),
  US = c("Bobwhite quail", "California quail", "Dusky grouse", "Gambel's quail", 
         "Mearn's quail", "Mountain quail", "Prairie chicken", "Ruffed grouse", 
         "Sage grouse", "Scaled quail", "Sharp-tailed grouse", "Wild turkey"),
  EU = c("Barbary partridge", "Capercaillie", "Common pheasant", "Common quail",
         "Grey partridge", "Hazel grouse", "Red-legged partridge","Red grouse", 
         "Rock Ptarmigan","Willow Grouse")
)

# --- 2. Filter data per region ---
game_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, North.America == 0, EU_not_UK == 0, 
                                Group == "Gamebird", Species %in% game_species_of_interest$UK),
  US = filtered_data %>% filter(UK == 0, North.America == 1, EU_not_UK == 0, 
                                Group == "Gamebird", Species %in% game_species_of_interest$US),
  EU = filtered_data %>% filter(UK == 0, North.America == 0, EU_not_UK == 1, 
                                Group == "Gamebird", Species %in% game_species_of_interest$EU)
)

# --- 3. Function to create a plot per region (Top 10 species only) ---
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 1))
  
  ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of Publications"
    )
}

# --- 4. Colour-blind friendly palette ---
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# --- 5. Generate plots per region ---
plots <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  game_data_regions,
  names(game_data_regions)
)

# --- 6. Combine with patchwork and add panel labels ---
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# ANALYSIS 4 - DUCK COMPARISON BY REGION ####

# --- 1. Define species-of-interest per region ---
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

# --- 2. Filter data per region ---
duck_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, North.America == 0, EU_not_UK == 0, 
                                Group == "Duck", Species %in% duck_species_of_interest$UK),
  US = filtered_data %>% filter(UK == 0, North.America == 1, EU_not_UK == 0, 
                                Group == "Duck", Species %in% duck_species_of_interest$US),
  EU = filtered_data %>% filter(UK == 0, North.America == 0, EU_not_UK == 1, 
                                Group == "Duck", Species %in% duck_species_of_interest$EU)
)

# --- 3. Function to create a plot per region (Top 10 species only) ---
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 1))
  
  ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of Publications"
    )
}

# --- 4. Colour-blind friendly palette ---
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# --- 5. Generate plots per region ---
plots <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  duck_data_regions,
  names(duck_data_regions)
)

# --- 6. Combine plots with patchwork and panel labels ---
wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )



# ANALYSIS 4 - GOOSE COMPARISON BY REGION ####

# --- 1. Define species-of-interest per region ---
goose_species_of_interest <- list(
  UK = c("Greylag goose", "Pink-footed goose", "Barnacle goose"),
  US = c("Canada goose", "Cackling goose", "Snow goose", "Ross's goose", 
         "Greater white-fronted goose", "Brant goose", "Emperor goose"),
  EU = c("Greylag goose", "Pink-footed goose", "Barnacle goose", 
         "Greater white-fronted goose", "Tundra bean goose")
)

# --- 2. Filter data per region ---
goose_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, North.America == 0, EU_not_UK == 0,
                                Group == "Goose", Species %in% goose_species_of_interest$UK),
  US = filtered_data %>% filter(UK == 0, North.America == 1, EU_not_UK == 0,
                                Group == "Goose", Species %in% goose_species_of_interest$US),
  EU = filtered_data %>% filter(UK == 0, North.America == 0, EU_not_UK == 1,
                                Group == "Goose", Species %in% goose_species_of_interest$EU)
)

# --- 3. Function to create a plot per region (Top 10 species only) ---
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 1))
  
  ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of Publications"
    )
}

# --- 4. Colour-blind friendly palette ---
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# --- 5. Generate plots per region ---
plots_goose <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  goose_data_regions,
  names(goose_data_regions)
)

# --- 6. Combine plots with patchwork and panel labels ---
wrap_plots(plots_goose, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )

# ANALYSIS 4 - WADER COMPARISON BY REGION ####

# --- 1. Define species-of-interest per region ---
wader_species_of_interest <- list(
  UK = c("Eurasian woodcock", "Common snipe", "Jack snipe", 
         "Eurasian golden plover", "Common coot", "Common moorhen"),
  
  US = c("American woodcock", "Wilson's snipe", "American coot"),
  
  EU = c("Eurasian woodcock", "Common snipe", "Jack snipe", 
         "Eurasian golden plover", "Common coot", "Common moorhen")
)

# --- 2. Filter data per region ---
wader_data_regions <- list(
  UK = filtered_data %>% filter(UK == 1, North.America == 0, EU_not_UK == 0,
                                Group == "Wader", Species %in% wader_species_of_interest$UK),
  US = filtered_data %>% filter(UK == 0, North.America == 1, EU_not_UK == 0,
                                Group == "Wader", Species %in% wader_species_of_interest$US),
  EU = filtered_data %>% filter(UK == 0, North.America == 0, EU_not_UK == 1,
                                Group == "Wader", Species %in% wader_species_of_interest$EU)
)

# --- 3. Function to create a plot per region (Top 10 species only) ---
create_species_plot <- function(df, fill_color) {
  
  species_summary <- df %>%
    group_by(Species) %>%
    summarise(Count = n(), .groups = "drop") %>%
    arrange(desc(Count)) %>%
    slice_head(n = 10) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 1))
  
  ggplot(species_summary, aes(x = fct_reorder(Species, Count), y = Percentage)) +
    geom_col(color = "black", fill = fill_color) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Species",
      y = "Percentage of Publications"
    )
}

# --- 4. Colour-blind friendly palette ---
region_colors <- c(
  "UK" = "#D55E00",
  "EU" = "#009E73",
  "US" = "#0072B2"
)

# --- 5. Generate plots per region ---
plots_wader <- Map(
  function(df, region) {
    create_species_plot(df, fill_color = region_colors[[region]])
  },
  wader_data_regions,
  names(wader_data_regions)
)

# --- 6. Combine plots with patchwork and panel labels ---
wrap_plots(plots_wader, ncol = 3) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag.position = c(0, 1),   # top-left of each panel
    plot.tag = element_text(face = "bold", size = 12)
  )


#===================================================================
#### ANALYSIS 5 - Publication and Journals ####

# 5a. Clean data, merge German journal name, and count occurrences
journal_counts <- filtered_data %>%
  filter(!is.na(`Source.Title`), `Source.Title` != "") %>%
  mutate(
    Source.Title = tolower(`Source.Title`),
    Source.Title = ifelse(Source.Title == "zeitschrift fur jagdwissenschaft",
                          "european journal of wildlife research",
                          Source.Title),
    Source.Title = str_to_title(Source.Title)  # ✅ convert to Title Case
  ) %>%
  group_by(Source.Title) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count)) %>%
  mutate(Percentage = round(count / sum(count) * 100, 1))

# Display the table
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

# 5c. Top journals for non-huntable species
journal_counts_nh <- non_huntable %>%
  filter(!is.na(`Source.Title`), `Source.Title` != "") %>%
  mutate(Source.Title = ifelse(`Source.Title` == "ZEITSCHRIFT FUR JAGDWISSENSCHAFT",
                               "EUROPEAN JOURNAL OF WILDLIFE RESEARCH", 
                               `Source.Title`)) %>%
  group_by(`Source.Title`) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count)) %>%
  mutate(Percentage = round(count / sum(count) * 100, 1))  # Added percentage column

top_journals_nh <- journal_counts_nh %>% slice_head(n = 10)

total_nh <- sum(journal_counts_nh$count)         # total papers
top10_count <- sum(top_journals_nh$count)        # papers in top 10
top10_percent <- round(top10_count / total_nh * 100, 1)  # cumulative percentage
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
filtered_data_time <- filtered_data %>%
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
#### ANALYSIS 6 - KEYWORD USAGE ####
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(purrr)
library(gridExtra)


# 6a. Define species/terms to exclude
exclude_keywords <- c(
  "Cervus elaphus", "White-tailed deer", "Odocoileus virginianus", "Elk", 
  "Red deer", "Waterfowl", "Deer", "Moose", "Alces alces", "Roe deer", 
  "Mule deer", "Capreolus capreolus", "Odocoileus hemionus", "Anas platyrhynchos", 
  "Canis lupus", "Centrocercus urophasianus", "Mallard", "Colinus virginianus", 
  "Fallow deer", "Alaska", "Ducks", "Birds", "Ungulates", "Ungulate", "Branta canadensis",
  "Wolf", "Cervidae", "Texas", "Greater Sage-Grouse", "Odocoileus-Virginianus", "wild boar"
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
    filter(!is.na(Author.Keywords)) %>%
    mutate(Author.Keywords = str_split(Author.Keywords, ";")) %>%  # split keywords
    unnest(Author.Keywords) %>%
    mutate(Author.Keywords = str_to_title(str_trim(Author.Keywords))) %>%  # normalize capitalization and trim
    filter(!(Author.Keywords %in% exclude_keywords), Author.Keywords != "", !is.na(Author.Keywords)) %>%  # exclude species
    group_by(Author.Keywords) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count)) %>%
    slice_head(n = 10) %>%  # top 10 keywords
    mutate(Percentage = round(count / sum(count) * 100, 1))
  
  # Print table
  cat("\nTop keywords for", label, "\n")
  print(df_keywords)
  
  # Plot
  p <- ggplot(df_keywords, aes(x = reorder(Author.Keywords, count), y = count, fill = Author.Keywords)) +
    geom_bar(stat = "identity", color = "black") +
    theme_minimal() +
    labs(title = paste("Top Keywords (Excl. Species Names) -", label),
         x = "Keywords", y = "Number of Occurrences") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    coord_flip()
  
  return(list(table = df_keywords, plot = p))
}


# 6d. Overall keywords
overall_keywords <- process_keywords(filtered_data, label = "Overall")


# 6e. Keywords by time chunks
keyword_results <- imap(year_chunks, function(range, label) {
  process_keywords(filtered_data, range[1], range[2], label)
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


#### ANALYSIS 6b -  Co-occurrence network - probably exclude ####

library(igraph)
library(ggraph)
library(stringr)
library(dplyr)

# 1. Define keywords/species to exclude
exclude_keywords <- c(
  "Cervus elaphus", "White-tailed deer", "Odocoileus virginianus", "Elk", 
  "Red deer", "Waterfowl", "Deer", "Moose", "Alces alces", "Roe deer", 
  "Mule deer", "Capreolus capreolus", "Odocoileus hemionus", "Anas platyrhynchos", 
  "Canis lupus", "Centrocercus urophasianus", "Mallard", "Colinus virginianus", 
  "Fallow deer", "Alaska", "Ducks", "Birds", "Ungulates", "Ungulate", "Branta canadensis",
  "Wolf", "Cervidae", "Texas", "Greater Sage-Grouse", "Odocoileus-Virginianus", "Wild Boar", 
  "Northern Bobwhite", "Sika Deer", "Quail", "Cervids"
)
exclude_keywords <- str_to_title(exclude_keywords)

# 2. Prepare list of keywords per publication (excluding species/terms)
keywords_list <- filtered_data %>%
  filter(!is.na(Author.Keywords), Author.Keywords != "") %>%
  mutate(Author.Keywords = str_split(Author.Keywords, ";")) %>%
  mutate(Author.Keywords = lapply(Author.Keywords, function(x) {
    x <- str_to_title(str_trim(x))
    x[!(x %in% exclude_keywords) & x != ""]
  })) %>%
  pull(Author.Keywords)

# Keep only publications with ≥2 keywords
keywords_list <- keywords_list[sapply(keywords_list, length) >= 2]

# 3. Create edge list with weights (co-occurrence counts)
edges <- do.call(rbind, lapply(keywords_list, function(x) {
  t(combn(x, 2))
}))
edges <- as.data.frame(edges, stringsAsFactors = FALSE)
colnames(edges) <- c("from", "to")

# Count co-occurrence frequency for weighting
edge_weights <- edges %>%
  group_by(from, to) %>%
  summarise(weight = n(), .groups = "drop")

# 4. Build igraph object with weights
co_occurrence_graph <- graph_from_data_frame(edge_weights, directed = FALSE)
co_occurrence_graph <- simplify(co_occurrence_graph, remove.multiple = TRUE, remove.loops = TRUE)

# 5. Define manual themes for keywords
keyword_themes <- list(
  Habitat = c("Habitat", "Habitat Use", "Habitat Selection", "Migration", "Diet", "Herbivory", "Browsing"),
  Population = c("Survival", "Mortality", "Reproduction", "Population Dynamics", "Predation"),
  Conservation = c("Conservation", "Climate Change", "Chronic Wasting Disease", "Wildlife"),
  Management = c("Hunting", "Management", "Wildlife Management", "Harvest")
)
theme_lookup <- unlist(lapply(names(keyword_themes), function(theme) {
  setNames(rep(theme, length(keyword_themes[[theme]])), keyword_themes[[theme]])
}))

# assign colors for each theme
theme_colors <- c(
  Habitat = "#1b9e77",
  Population = "#d95f02",
  Conservation = "#7570b3",
  Management = "#e7298a",
  Other = "grey"
)

# 6. Focus on top keywords for plotting (top 20 by frequency)
keyword_freq <- table(unlist(keywords_list))
top_keywords_for_plot <- names(sort(keyword_freq, decreasing = TRUE))[1:20]
co_occurrence_sub <- induced_subgraph(co_occurrence_graph, vids = top_keywords_for_plot)

# Map manual themes to nodes
V(co_occurrence_sub)$Theme <- theme_lookup[V(co_occurrence_sub)$name]
V(co_occurrence_sub)$Theme[is.na(V(co_occurrence_sub)$Theme)] <- "Other"

# 7. Plot network with edge weights and theme colors
set.seed(123)
ggraph(co_occurrence_sub, layout = "fr") +
  geom_edge_link(aes(width = weight), alpha = 0.4, color = "gray50") +
  geom_node_point(aes(color = Theme), size = 5) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  scale_color_manual(values = theme_colors) +
  scale_edge_width(range = c(0.5, 3)) +  # Thicker lines = stronger co-occurrence
  theme_void() +
  labs(title = "Co-occurrence Network of Top Keywords (Excl. Species Names) by Theme",
       color = "Theme", edge_width = "Co-occurrence")


#===================================================================
#### ANALYSIS 7 - Funders ####

library(dplyr)
library(stringr)
library(purrr)
library(tidyr)
library(stringdist)

# Load the Data
df <- filtered_data %>%
  mutate(row_id = row_number())


# 1. Define Keyword Lists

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

# Helper to reorder and de-duplicate
refine_keywords <- function(keywords) {
  keywords %>%
    unique() %>%                       # remove duplicates
    .[order(nchar(.), decreasing = TRUE)]  # sort by length (longest first)
}

academic_keywords <- refine_keywords(academic_keywords)
government_keywords <- refine_keywords(government_keywords)
industry_keywords <- refine_keywords(industry_keywords)
ngo_philanthropic_keywords <- refine_keywords(ngo_philanthropic_keywords)



# 2. Helper Functions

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


# 3.  Apply Classification with Debug Info

df_non_blank <- df %>%
  filter(!is.na(Funding.Orgs) & str_trim(Funding.Orgs) != "")

df_funders <- df_non_blank %>%
  mutate(Funding.Orgs = str_split(Funding.Orgs, ";")) %>%
  unnest(Funding.Orgs) %>%
  mutate(Funding.Orgs = str_squish(Funding.Orgs)) %>%
  filter(Funding.Orgs != "") %>%
  rowwise() %>%
  mutate(classifications = list(classify_funder_verbose(Funding.Orgs))) %>%
  unnest_wider(classifications) %>%
  ungroup()


# 4. Funder-Level Summary (including Other_Unclassified)

funder_summary <- df_funders %>%
  group_by(Funding.Orgs) %>%
  summarise(
    Academic = max(Academic),
    Government = max(Government),
    Industry = max(Industry_Corporate),
    NGO = max(NGO_Philanthropic),
    Other = max(Other_Unclassified),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = Academic:Other, names_to = "Category", values_to = "Flag") %>%
  filter(Flag == 1) %>%
  count(Category, name = "Num_Funders")


# 5. Paper-Level Summary (including Other_Unclassified)

paper_summary <- df_funders %>%
  group_by(row_id) %>%  # group by paper
  summarise(
    Academic = max(Academic),
    Government = max(Government),
    Industry = max(Industry_Corporate),
    NGO = max(NGO_Philanthropic),
    Other = max(Other_Unclassified),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = Academic:Other, names_to = "Category", values_to = "Flag") %>%
  filter(Flag == 1) %>%
  count(Category, name = "Num_Papers") %>%
  mutate(Percent = round(100 * Num_Papers / sum(Num_Papers), 1))



# 6. Count papers with 0, 1, or multiple funders

funder_counts_per_paper <- df %>%
  mutate(
    num_funders = case_when(
      is.na(Funding.Orgs) | str_trim(Funding.Orgs) == "" ~ 0L,
      TRUE ~ str_count(Funding.Orgs, ";") + 1L
    )
  ) %>%
  summarise(
    no_funders = sum(num_funders == 0),
    single_funder = sum(num_funders == 1),
    multiple_funders = sum(num_funders > 1),
    total_papers = n()
  ) %>%
  mutate(
    no_funders_pct = round(100 * no_funders / total_papers, 1),
    single_funder_pct = round(100 * single_funder / total_papers, 1),
    multiple_funders_pct = round(100 * multiple_funders / total_papers, 1)
  )

funder_counts_per_paper


# 7.  Multi-Category / Collaborative Papers (including Other)

multi_category <- df_funders %>%
  group_by(row_id) %>%
  summarise(
    Categories = paste(c(
      if (max(Academic) == 1) "Academic",
      if (max(Government) == 1) "Government",
      if (max(Industry_Corporate) == 1) "Industry",
      if (max(NGO_Philanthropic) == 1) "NGO",
      if (max(Other_Unclassified) == 1) "Other"
    ), collapse = "|"),
    .groups = "drop"
  ) %>%
  count(Categories) %>%
  mutate(Percent = round(100 * n / sum(n), 1))

top10_combinations <- multi_category %>%
  arrange(desc(n)) %>%        # sort by count descending
  slice_head(n = 10) %>%       # keep top 5
  dplyr::select(Categories, n, Percent)  # keep only relevant columns

top10_combinations


# 8.  Top Funders per Category (including Other)

top_funders_category <- df_funders %>%
  pivot_longer(cols = c(Academic, Government, Industry_Corporate, NGO_Philanthropic, Other_Unclassified),
               names_to = "Category", values_to = "Flag") %>%
  filter(Flag == 1) %>%
  count(Category, Funding.Orgs, sort = TRUE) %>%
  group_by(Category) %>%
  slice_head(n = 10) %>%
  ungroup()

# 9. Top Unclassified Funders Only

top_unclassified_funders <- df_funders %>%
  filter(Other_Unclassified == 1 &
           Academic + Government + Industry_Corporate + NGO_Philanthropic == 0) %>%
  count(Funding.Orgs, sort = TRUE) %>%
  slice_head(n = 20)


# 10. Plot Paper-Level Funding Distribution (including Other)

category_plot <- paper_summary %>%
  mutate(Category = recode(
    Category,
    "Government" = "Government",
    "Academic" = "Academic",
    "NGO" = "NGO",
    "Industry" = "Industry",
    "Other" = "Other"
  )) %>%
  mutate(Category = factor(Category, levels = c("Government", "Academic", "NGO", "Industry", "Other")))

CategoryFunding_plot <- category_plot %>%
  mutate(
    Category = factor(Category, 
                      levels = c("Government", "Academic", "NGO", "Industry", "Other"))
  ) %>%
  ggplot(aes(x = Category, 
             y = Percent / 100, 
             fill = Category)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  scale_y_continuous(labels = label_number(accuracy = 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Proportion of Papers by Funding Category",
    x = "Funding Category",
    y = "Proportion of Papers"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5)
  )

CategoryFunding_plot

# 11. Optional: Export Funder-Level Details

#write.csv(df_funders, "funder_level_classification_with_other.csv", row.names = FALSE)


# 12. Output All Summaries

list(
  Funder_Level_Summary = funder_summary,
  Paper_Level_Summary = paper_summary,
  Multi_Category_Papers = multi_category,
  Top_Funders_Per_Category = top_funders_category,
  Top_Unclassified_Funders = top_unclassified_funders
)


# 13. Robustness Check: Unclassified Funders - takes a while to run

#Samples ~10% of  papers (can adjust proportion).
#Computes the proportion of funders that remain unclassified.
#Repeats this 100 times with replacement to give a bootstrap estimate of the mean, SD, and 95% confidence interval.

set.seed(123) # for reproducibility

# Function to calculate unclassified proportion in a sample
calculate_unclassified <- function(df_sample) {
  df_sample %>%
    mutate(Funding.Orgs = str_split(Funding.Orgs, ";")) %>%
    unnest(Funding.Orgs) %>%
    mutate(Funding.Orgs = str_squish(Funding.Orgs)) %>%
    filter(Funding.Orgs != "") %>%
    rowwise() %>%
    mutate(classifications = list(classify_funder_verbose(Funding.Orgs))) %>%
    unnest_wider(classifications) %>%
    ungroup() %>%
    summarise(
      total_funders = n(),
      unclassified_funders = sum(Other_Unclassified),
      prop_unclassified = unclassified_funders / total_funders
    ) %>%
    pull(prop_unclassified)
}

# 13a. Simple random sample check (e.g., 10% of papers)
sample_size <- ceiling(0.1 * nrow(df_non_blank))
sample_prop <- calculate_unclassified(df_non_blank %>% sample_n(sample_size))
cat("Proportion unclassified in 10% random sample:", round(sample_prop, 3), "\n")

# 13b. Bootstrap resampling (e.g., 100 resamples)
n_resamples <- 100
bootstrap_props <- map_dbl(1:n_resamples, ~ {
  df_sample <- df_non_blank %>% sample_n(sample_size, replace = TRUE)
  calculate_unclassified(df_sample)
})

# Summary statistics
bootstrap_summary <- tibble(
  mean_unclassified = mean(bootstrap_props),
  sd_unclassified = sd(bootstrap_props),
  ci_lower = quantile(bootstrap_props, 0.025),
  ci_upper = quantile(bootstrap_props, 0.975)
)

bootstrap_summary

library(ggplot2)

ggplot(tibble(prop = bootstrap_props), aes(x = prop)) +
  geom_histogram(binwidth = 0.005, fill = "steelblue", color = "white") +
  labs(title = "Bootstrap Distribution of Proportion Unclassified",
       x = "Proportion Unclassified", y = "Frequency") +
  theme_minimal()


# ANALYSIS 7 - REGIONAL FUNDING PATTERNS OVERALL ####

# Convert the three region indicator columns into a single 'Region' variable
df_funders_long <- df_funders %>%
  pivot_longer(cols = c(North.America, UK, EU_not_UK),
               names_to = "Region",
               values_to = "Flag") %>%
  filter(Flag == 1) %>%   # keep only rows where region = 1
  dplyr::select(-Flag)

# 1. Paper-level summary by region 
regional_funding_summary <- df_funders_long %>%
  group_by(row_id, Region) %>%
  summarise(
    Academic = max(Academic),
    Government = max(Government),
    Industry = max(Industry_Corporate),
    NGO = max(NGO_Philanthropic),
    Other = max(Other_Unclassified),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = Academic:Other, names_to = "Category", values_to = "Flag") %>%
  filter(Flag == 1) %>%
  count(Region, Category, name = "Num_Papers") %>%
  group_by(Region) %>%
  mutate(Percent = round(100 * Num_Papers / sum(Num_Papers), 1)) %>%
  ungroup()


regional_funding_summary

# ANALYSIS 7 - COMPARE DOMINANT FUNDERS BETWEEN REGIONS ----
regional_rank_summary <- regional_funding_summary %>%
  group_by(Region) %>%
  arrange(Region, desc(Percent)) %>%
  mutate(Rank = row_number()) %>%
  ungroup()


# 14b. Plot
# Convert Percent to Proportion, rename regions, and reorder categories
regional_funding_summary_prop <- regional_funding_summary %>%
  mutate(
    Region = case_when(
      Region == "EU_not_UK" ~ "Europe",
      Region == "UK" ~ "UK",
      Region == "North.America" ~ "North America",
      TRUE ~ Region
    ),
    Proportion = Percent / 100,
    Category = factor(Category, 
                      levels = c("Government", "Academic", "NGO", "Industry", "Other"))
  )

# Plot
FundingRegion_plot <- ggplot(regional_funding_summary_prop, 
                             aes(x = Region, y = Proportion, fill = Category)) +
  geom_bar(stat = "identity", 
           position = position_dodge(width = 0.8), 
           width = 0.7) +
  scale_y_continuous(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic(base_size = 14) +
  labs(
    title = "Proportion of Papers by Funding Category Across Regions",
    x = "Region",
    y = "Proportion of Papers",
    fill = "Funding Category"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

FundingRegion_plot


# 14c. Regional Co-Funding Combination Summary
regional_combo_table <- df_funders_long %>%
  # Combine categories per paper and region
  group_by(row_id, Region) %>%
  summarise(
    Categories = paste(c(
      if (max(Academic) == 1) "Academic",
      if (max(Government) == 1) "Government",
      if (max(Industry_Corporate) == 1) "Industry",
      if (max(NGO_Philanthropic) == 1) "NGO"
    ), collapse = "|"),
    .groups = "drop"
  ) %>%
  # Count papers per category and region
  count(Region, Categories, name = "Num_Papers") %>%
  # Compute % per region
  group_by(Region) %>%
  mutate(Percent = round(100 * Num_Papers / sum(Num_Papers), 1)) %>%
  ungroup() %>%
  # Pivot to wide: one row per category
  pivot_wider(
    names_from = Region,
    values_from = Percent,
    values_fill = 0
  )


# Top 10 overall categories by total % - POSSIBLY EXCLUDE
top10_combos <- regional_combo_table %>%
  mutate(TotalPercent = rowSums(across(c(UK, North.America, EU_not_UK)))) %>%
  slice_max(TotalPercent, n = 10) %>%
  dplyr::select(-TotalPercent)


#  Top 10 per region 
top10_per_region <- regional_combo_table %>%
  pivot_longer(cols = c(UK, North.America, EU_not_UK),
               names_to = "Region",
               values_to = "Percent") %>%
  group_by(Region) %>%
  slice_max(Percent, n = 10) %>%
  ungroup()


# ANALYSIS 7 - TEMPORAL FUNDING ANALYSIS ----
#Ful time blocks of 1975-1990, 1991-2005 and 2006-2023 did not capture a good distrubution of 
#funders - porbably as it wasnt key to add this info initially. Used same time periods as keywords above.
#Time_Block Papers_With_Funding: 1975–1990 = 9, 1991–2005 = 315, 2006–2023 = 17708

df_funders_time <- df_funders %>%
  mutate(
    Time_Block = case_when(
      Year >= 1990 & Year <= 2000 ~ "1990–2000",
      Year >= 2001 & Year <= 2010 ~ "2001–2010",
      Year >= 2011 & Year <= 2024 ~ "2011–2024",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Time_Block))

papers_with_funding_by_time <- df_funders_time %>%
  distinct(row_id, Time_Block) %>%
  count(Time_Block, name = "Papers_With_Funding")

papers_with_funding_by_time



# Create paper summary with both counts and percentages
paper_summary_time <- df_funders_time %>%
  group_by(row_id, Time_Block) %>%
  summarise(
    Academic = max(Academic),
    Government = max(Government),
    Industry = max(Industry_Corporate),
    NGO = max(NGO_Philanthropic),
    Other = max(Other_Unclassified),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = Academic:Other,
    names_to = "Category",
    values_to = "Flag"
  ) %>%
  filter(Flag == 1) %>%
  count(Time_Block, Category, name = "Num_Papers") %>%
  group_by(Time_Block) %>%
  mutate(
    Percent = round(100 * Num_Papers / sum(Num_Papers), 1)
  ) %>%
  ungroup()

# Combine percent and counts into a single column
paper_summary_time_wide <- paper_summary_time %>%
  mutate(Percent_Count = paste0(Percent, "% (", Num_Papers, ")")) %>%
  dplyr::select(Time_Block, Category, Percent_Count) %>%
  pivot_wider(
    names_from = Time_Block,
    values_from = Percent_Count,
    values_fill = "0"
  )

# View table
paper_summary_time_wide


# Plot funding composition by time block
ggplot(
  paper_summary_time %>%
    mutate(
      Category = factor(Category,
                        levels = c("Government", "Academic", "NGO", "Industry", "Other")),
      Time_Block = factor(Time_Block,
                          levels = c("1990–2000", "2001–2010", "2011–2024"))  # <- updated
    ),
  aes(x = Category, y = Percent / 100, fill = Category)
) +
  geom_col(width = 0.7, show.legend = FALSE) +
  facet_wrap(~ Time_Block) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Funding Composition of Papers by Time Period",
    x = "Funding Category",
    y = "Proportion of Papers"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

