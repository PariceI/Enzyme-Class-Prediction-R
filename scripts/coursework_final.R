# COURSEWORK 2: ENZYME CLASS PREDICTION FROM UNIPROT DATA

# Goal: Predict enzyme commission (EC number) main class (1-7) from protein sequences
# Data Source: UniProt (tabular format)

# Classes:
# 1. Oxidoreductases
# 2. Transferases
# 3. Hydrolases
# 4. Lyases
# 5. Isomerases
# 6. Ligases
# 7. Translocases

# SET UP & PACKAGES

options(warn = -1)

# Set working directory

# setwd("C:/Users/paric/Documents/complete_coursework") # Remove when run
# getwd()

# Load Required Packages

library(tidyverse) # Data cleaning
library(dplyr) # Data manipulation
library(Peptides) # Provides biochemical properties for protein sequences
library(caret) # Machine learning pipeline
library(randomForest) # Random forest classifier
library(ggplot2) # Visualisation
library(plotly) # Interactive plots

# Set seed for Reproducibilty

set.seed(16)

# Load UniProt data

uniprot_data <- read.delim("uniprot_data.tsv")

# CHECK DATA STRUCTURE

colnames(uniprot_data) # Check column names
nrow(uniprot_data) # Check number of rows
str(uniprot_data) # Check data structure
head(uniprot_data, 3) # Check first three rows of data

uniprot_data$ec.class <- substr(uniprot_data$EC.number, 1, 1) # Extract EC class from first digit of EC Number

table(uniprot_data$ec.class) # Check class distribution

class_distribution <- table(uniprot_data$ec.class)

# Visualise class distribution

class_names <- c("1: Oxidoreductases", "2: Transferases", "3: Hydrolases",
                 "4: Lyases", "5: Isomerases", "6: Ligases", "7: Translocases")

class_colours <- c("red", "orange", "green", "darkgreen",
                   "blue", "purple", "pink")

barplot(class_distribution,
        main = "Distribution of Enzyme Class",
        xlab = "Enzyme Class",
        ylab = "Number of Enzymes",
        col = class_colours,
        ylim = c(0, 2000)
)

legend("topright",
       legend = class_names,
       fill = class_colours,
       cex = 0.6,
       col = "white")

# Signficant class imbalance
# Classes 2 and 3 are overrepresented
# Classes 4, 5, 6, and 7 are underrepresented
# Model will likely have higher accuracy for classes 2 and 3
# Minority classes will have poorer performance

# CLEANING DATA

amino_acids <- c("A","C","D","E","F","G","H","I","K","L", "M","N","P","Q","R","S","T","V","W","Y")

clean_data <- uniprot_data %>%
  
  # Remove incomplete entries
  
  filter(!is.na(EC.number)) %>% # Removes rows with missing EC number
  filter(!is.na(Sequence)) %>% # Removes rows with missing sequence
  filter(Sequence != "") %>% # Removes rows with empty space
  
  # Standarise sequences
  
  mutate(Sequence = str_to_upper(Sequence)) %>% # Sequences to uppercase
  mutate(Sequence = str_remove_all(Sequence, "[^A-Z]")) %>% # Removes non-amino acid characters
  
  # EC class column
  
  mutate(ec_class = substr(`EC.number`, 1, 1)) %>% # Creates new ec_class column
  filter(ec_class %in% c("1", "2", "3", "4", "5", "6", "7")) %>% # Keeps only valid ec classes
  
  distinct(Sequence, .keep_all = TRUE)  %>% # Removes duplicate sequences
  select(Sequence, ec_class) # Extracts just two needed columns

glimpse(clean_data) # Summary of clean data structure

# Save clean data 

write.csv(clean_data, "clean_data.csv")

# Check clean data structure

colnames(clean_data) # Check column names
str(clean_data) # check data structure

# Compare raw vs clean data

original_rows <- nrow(uniprot_data)
cleaned_rows <- nrow(clean_data) 
rows_lost <- original_rows - cleaned_rows # 5
percent_kept <- ((cleaned_rows / original_rows) * 100)
percent_lost <- (100 - percent_kept)

# Visualise data cleaned

pie(c(percent_kept, percent_lost),
    labels = c(paste0("Sequences kept: ", cleaned_rows, " (", round(percent_kept, 1), "%)"),
               paste0("Sequences lost: ", rows_lost, " (", round(percent_lost, 2), "%)")),
    col = c("purple", "green"),
    main = "Data Cleaning Results")

# Lost only 5 sequences from data clean - kept 99.9% of sequences
# Expected as used Swiss-prot (reviewed) data from UniProt

# FEATURE EXTRACTION

# Goal: Calculate amino acid percentage composition from protein sequence
# Input: protein sequence
# Output: Numeric vector representing percentage of each amino acid in protein sequence

aa_percentage <- function(Sequence) {
  seq_characters <- strsplit(Sequence, "")[[1]] # Splits sequence into single amino acid characters
  total <- length(seq_characters) # Finds number of amino acids in sequence
  result <- numeric(20) # Create numeric vector with 20 positions
  names(result) <- c("A","C","D","E","F","G","H","I","K","L", "M","N","P",
                     "Q","R","S","T","V","W","Y") # Assign amino acid names # Name vector elements with amino acid codes
  
  # Calculate the percentage of each amino acid
  
  for(i in 1:20) { # Loop through each amino acid
    aa <- names(result)[i] # Get current amino acid name (at "ith" position)
    count <- sum(seq_characters == aa) # Compare amino acids in given sequence to defined amino acid names
    result[i] <- (count / total) * 100 # Returns result at appropriate position on vector
  }
  
  return(result) # Returns percentage of amino acid
}

print(aa_percentage("AWVASCW")) 
print(aa_percentage("TTTTTTTCCCCVVR")) # Check if function works

# Biochemical feature extraction

# Goal: Extract biochemical properties from a protein sequence
# Input: Protein sequence (string of amino acids)
# Output: Data frame of 4 biochemical features (& original sequence)
# Package: Peptides

features <- function(Sequence){ 
  features <- data.frame(Sequence = Sequence, # Create dataframe containing four biochemical properties
                         hyrdophobicity = hydrophobicity(Sequence), 
                         pI = pI(Sequence), # pH of zero net charge
                         charge = charge(Sequence, pH = 7), # Net charge at pH 7
                         mw = mw(Sequence)) # Molecular weight
  
  return(features) # Returns biochemical features of protein sequence
}

# Combine features

# Goal: Combine amino acid percentage composition with biochemical properties
# Input: Amino acid sequence
# Output: Complete data frame with 1 sequence (reference) column, 4 biochemical properties, 20 amino acid percentage compositions
# Total : 25 columns

combined_features <- function(Sequence){ 
  biochem <- features(Sequence) # Extract 4 biochemical properties and protein sequence
  aa_per <- aa_percentage(Sequence) # Extract amino acid percentage compositions
  aa_dataframe <- as.data.frame(t(aa_per)) # Convert to dataframe
  combined <- cbind(biochem, aa_dataframe) # Combine all 25 features
  return(combined)
}

test <- combined_features("AACRPVWTTT")
print(test) # Checking

# Apply all features to each sequence

all_enzyme <- bind_rows(lapply(clean_data$Sequence, combined_features)) # Applies combined_features to each sequence and all data frames into one
all_enzyme$ec_class <- clean_data$ec_class # Add ec_class from clean data to features dataframe
aa_columns <- 6:25 # Adds amino acid columns from position 6 through 25
colnames(all_enzyme)[aa_columns] <- paste0("percentage_", colnames(all_enzyme)[aa_columns])
print(head(all_enzyme, 3)) # Checking

# Check data structure

str(all_enzyme)

# Save data

write.csv(all_enzyme, "extracted_enzyme_features.csv")

# Extracted 24 properties from protein sequence
# 20 amino acid percentage compositions, 4 biochemical properties (hydrophobicity, charge, pH and mw)

# SPLIT DATA 

features <- all_enzyme

# Set seed for reproducibility

set.seed(16)

# Train/validation/test split

train <- createDataPartition(features$ec_class, p = 0.8, list = FALSE) # Splits data
train_data <- features[train, ] # 80% training data
leftover_data <- features[-train, ] # 20% left over

validation <- createDataPartition(leftover_data$ec_class, p = 0.5, list = FALSE) # Splits leftover data 50:50 into validation and test sets
val_data <- leftover_data[validation, ] 
test_data <- leftover_data[-validation, ]

# Save each data split separately

write.csv(train_data, "train_data.csv")
write.csv(val_data, "val_data.csv")
write.csv(test_data, "test_data.csv")

# Check distribution 

# Visualise distribution of data set split

dataset_sizes <- c(Train = nrow(train_data), 
                   Validation = nrow(val_data), 
                   Test = nrow(test_data))

barplot(dataset_sizes,
        col = c("red", "purple", "blue"),
        main = "Dataset Split",
        ylab = "Number of Enzymes",
        ylim = c(0, max(dataset_sizes) * 1.1)
)
text(x = 1:3, 
     y = dataset_sizes + max(dataset_sizes) * 0.02,
     labels = dataset_sizes,
     font = 2)

# Split data 80:10:10

# Prepare data for model by removing sequence column
# Sequence is not a predictive feature
# Keep numerical features

train_model <- train_data %>% select(-Sequence)
val_model <- val_data %>% select(-Sequence)
test_model <- test_data %>% select(-Sequence)

# 80% training data: learn patterns from majority of data
# 10% validation data: tune model parameters for best model
# 10% test data: evaluation of unseen data

# TRAIN MODEL

set.seed(16)

# Convert target variable to factor which is needed for classification

train_model$ec_class <- as.factor(train_model$ec_class)
val_model$ec_class <- as.factor(val_model$ec_class)
test_model$ec_class <- as.factor(test_model$ec_class)

# Train random forest classifier

rf_model <- randomForest(
  ec_class ~ ., # Tells classifier to use other columns to predict ec-class
  data = train_model, # Use training data
  ntree = 500, # Number of decision tree
  importance = TRUE, # Calculate feature importance
  do.trace = 50 # Print progress every 50 trees
)

# Validation set

val_predictions <- predict(rf_model, val_model) # Generates predictions based on validation data
val_cm <- confusionMatrix(val_predictions, val_model$ec_class) # Calculate confusion matrix
print(val_cm) # Displays results

# Final model

test_predictions <- predict(rf_model, test_model) # Generates prediction on test set
test_cm <- confusionMatrix(test_predictions, test_model$ec_class) # Calculate confusion matrix
print(test_cm) # Displays results

final_accuracy <- test_cm$overall["Accuracy"]
print(final_accuracy)

# EVALUATION AND ANALYSIS

# Final prediction data frame

final_prediction <- data.frame(
  ID = 1:nrow(test_model), # ID for each sample
  True = test_model$ec_class, # True ec_class for sample
  Predicted = test_predictions, # Model predicted ec_class for sample
  Correct = test_predictions == test_model$ec_class # TRUE if prediction matches actual
)

# Save file

write.csv(final_prediction, "predictions.csv", row.names = FALSE)

head(final_prediction, 20) # Display results

# Calculate final accuracy

accuracy <- mean(final_prediction$Correct) * 100
print(accuracy)

# Random forest error rate

plot(rf_model, 
     main = "Random Forest Error Rate",
     col = c("black", rainbow(7)),          
     lwd = 2,
     lty = 1)

# Legend

legend("topright", 
       legend = c("Overall Error", paste("Class", 1:7)),
       col = c("black", rainbow(7)),
       lwd = 2,
       bg = "white",
       cex = 0.8)

dev.copy(png, "error_plot.png", width = 900, height = 650)
dev.off() # Save

# Interactive confusion matrix heat map

conf_matrix <- as.matrix(test_cm$table) # Convert test confusion matrix from table format to matrix format

p <- plot_ly( # Create interactive plot 'p'
  z = conf_matrix, # Confusion matrix data
  type = "heatmap", # Colour coded heat map
  colorscale = "Viridis",
) %>%
  layout(
    xaxis = list(title = "True Enzyme Class"),
    yaxis = list(title = "Predicted Enzyme Class"),
    title = paste("Test Set Accuracy:", round(final_accuracy * 100, 1), "%")
  )

print(p) # Display

ggplotly(p)

# Save

htmlwidgets::saveWidget(p, "interactive_plot.html")

# Confusion matrix shows models prediction capabilities

# DISCUSSION

# Model achieved 59.3% accuracy
# Model outperforms random chance of 14.3% for 7 classes

class_accuracy <- diag(test_cm$table) / colSums(test_cm$table)
print(round(class_accuracy * 100, 1)) # Table confusion matrix

# Confusion matrix shows how well model has predicted correct ec class
# Test confusion matrix shows high accuracy for classes 2, 3, 7
# Class 2 - 80.5%
# Class 3 - 59.5%
# Class 7 - 90%
# Overall accuracy reduced to 59.3% due to poor performance for classes 1,4,5,6

# Somewhat expected due to class imbalance
# Class 2 and 3 were over represented
# Classes 1,4,5,6 and 7 were underrepresented

# Class 7 got the best accuracy despite under representation
# Class 7 enzymes are translocases
