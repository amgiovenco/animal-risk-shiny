# Animal Conservation Risk Explorer (R Shiny)

An interactive R Shiny app that predicts an animal's IUCN conservation risk
(High / Medium / Low / Unknown) from basic biological traits with a **random
forest classifier**.

## Run it

```r
# from GitHub (no download needed)
install.packages(c("shiny", "bslib", "plotly", "DT", "ranger", "rpart", "nnet", "class"))
shiny::runGitHub("animal-risk-shiny", "amgiovenco")

# or locally, from the repo folder
shiny::runApp()
```

Packages: `install.packages(c("shiny", "bslib", "plotly", "DT", "ranger", "rpart", "nnet", "class"))`
(`dplyr` is also needed if you re-run the data prep script).

## What's in the app

| Tab | What it does |
|---|---|
| **Overview** | Answers the four report questions: what data, why, how I analyzed it, and what I found (with figures and tables) |
| **Explore data** | Missing-data chart, status distribution, trait-by-risk box plots, Class → Diet → Size → Risk Sankey, searchable data table |
| **Train a model** | Sidebar controls for the data filters, features, class weights and random-forest hyperparameters (trees, mtry, depth, leaf size). Shows accuracy vs. majority baseline, balanced accuracy, macro F1, confusion matrix, feature importance and a run log for comparing settings |
| **Compare models** | Random forest vs. decision tree, multinomial logistic regression, k-NN and a majority-class baseline on the same split |
| **Predict** | Enter traits (or load a real animal) and get class probabilities from the current forest |
| **How it works** | The math: Gini impurity, bagging, random feature subsets, variance reduction, class weights, evaluation metrics |

## Data

* Source: [Animal Planet dataset, Kaggle](https://www.kaggle.com/datasets/lainguyn123/animal-planet), 29,357 species
* `data-raw/prep_data.R` parses the raw text (for example "16-60 kg" becomes 38 kg) and writes
  `data/animals_clean.csv` (23,553 animals with an IUCN status, about 3.7 MB). The app only reads this file.
* The raw file (`data-raw/animals_info.csv`, 12 MB) is not committed. Download it from Kaggle to re-run the prep.

## Challenges

1. **Critically Endangered labels**: the raw data writes "Critically endangered (CR)", so my inital mapping
   (which expected "Critically Endangered") sent all 986 CR animals to "Unknown Risk". Statuses are now matched by IUCN code.
2. **Shifted taxonomy rows**: about 380 subspecies rows had their columns shifted, so mammals like the Bengal tiger
   were coded as "Other". The real class is recovered from later in the row.
3. **Imputation leakage**: median imputation now uses training rows only.
4. **Honest evaluation**: every accuracy is shown next to the majority-class baseline, plus balanced accuracy and macro F1.

## Deploying to shinyapps.io

```r
install.packages("rsconnect")
rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")  # from shinyapps.io > Account > Tokens
rsconnect::deployApp(appName = "animal-risk-shiny",
                     appFiles = c("app.R", "R/helpers.R", "data/animals_clean.csv"))
```

## Repo layout

```
app.R                  UI + server
R/helpers.R            data prep, random forest training, metrics, model comparison
data/animals_clean.csv cleaned data used by the app
data-raw/prep_data.R   raw Kaggle CSV -> cleaned CSV
```
