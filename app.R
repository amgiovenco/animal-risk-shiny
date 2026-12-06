# =============================================================================
# Animal Conservation Risk Explorer
# Author: Alessandra Giovenco
#
# Run locally:   shiny::runApp()
# Run from GitHub (once pushed):
#   shiny::runGitHub("<repo-name>", "amgiovenco")
#
# Functions for data prep / modeling live in R/helpers.R (Shiny sources the R/
# folder automatically). The cleaned data comes from data-raw/prep_data.R.
# =============================================================================

library(shiny)
library(bslib)
library(plotly)
library(DT)
library(ranger)
library(rpart)
library(nnet)
library(class)

animals <- load_animals("data/animals_clean.csv")

#  findings computed once at startup (used on the Overview tab)
PRESET_ORIGINAL <- default_params()
PRESET_IMPROVED <- modifyList(
  default_params(),
  list(
    include_unknown = FALSE,
    min_measured = 3,
    class_feature = "group",
    balance = "balanced",
    num_trees = 300,
    max_depth = 0,
    min_node_size = 5
  )
)
findings <- list(
  original = run_experiment(animals, PRESET_ORIGINAL),
  improved = run_experiment(animals, PRESET_IMPROVED)
)

pct <- function(x, digits = 1) {
  paste0(formatC(100 * x, format = "f", digits = digits), "%")
}
fmt_n <- function(x) format(x, big.mark = ",")

# plot styling
INK <- "#0b0b0b"
INK_2 <- "#52514e"
GRID <- "#e7e6e2"
SERIES <- c("#FFC8D2", "#d2ffc8", "#c8d2ff")

style_plot <- function(p, ...) {
  p |>
    layout(
      font = list(
        family = "system-ui, -apple-system, Segoe UI, sans-serif",
        size = 12,
        color = INK_2
      ),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor = "rgba(0,0,0,0)",
      hoverlabel = list(
        bgcolor = "white",
        bordercolor = GRID,
        font = list(color = INK)
      ),
      margin = list(l = 10, r = 10, t = 10, b = 10),
      ...
    ) |>
    config(
      displaylogo = FALSE,
      modeBarButtonsToRemove = c(
        "lasso2d",
        "select2d",
        "autoScale2d",
        "zoomIn2d",
        "zoomOut2d"
      )
    )
}
axis <- function(title = "", ...) {
  list(
    title = list(text = title, font = list(size = 12)),
    gridcolor = GRID,
    zerolinecolor = GRID,
    linecolor = GRID,
    tickfont = list(color = INK_2),
    ...
  )
}

# UI
theme <- bs_theme(
  version = 5,
  bg = "#fcfcfb",
  fg = INK,
  primary = "#FFC8D2",
  "link-color" = "#FF617D",
  "link-hover-color" = "#FF3558",
  base_font = font_collection(
    "system-ui",
    "-apple-system",
    "Segoe UI",
    "Roboto",
    "sans-serif"
  ),
  "card-border-color" = GRID,
  "border-radius" = "0.6rem"
)

css <- "
  .navbar-brand { font-weight: 650; letter-spacing: -0.01em; }
  .lead-q { font-size: 0.78rem; text-transform: uppercase; letter-spacing: .06em;
            color: #6b6a66; font-weight: 600; margin-bottom: .25rem; }
  .muted { color: #6b6a66; }
  .stat-num { font-size: 2rem; font-weight: 650; line-height: 1.1; }
  .stat-sub { color: #6b6a66; font-size: .85rem; }
  .callout { border-left: 4px solid #eda100; background: #fff8e6; padding: .75rem 1rem;
             border-radius: .4rem; margin: .5rem 0 1rem; }
  .callout.good { border-color: #1baf7a; background: #ecf8f2; }
  .pred-badge { display:inline-block; padding:.35rem .8rem; border-radius:999px;
                font-weight:650; color:white; font-size:1.1rem; }
  .lifecycle { display:flex; flex-wrap:wrap; gap:.5rem; margin:.5rem 0 0; padding:0; list-style:none; }
  .lifecycle li { background:#f1f0ec; border-radius:.5rem; padding:.45rem .7rem; font-size:.9rem; }
  .lifecycle li b { color:#2a78d6; margin-right:.3rem; }
  .sidebar h6 { margin-top: .4rem; }
  table.dataTable td, table.dataTable th { font-size: .88rem; }
    .card-header .d-flex { gap: 1rem; flex-wrap: wrap; }
  .card-header .shiny-input-container { margin-bottom: 0; width: auto; }
"

stat_card <- function(title, value_id, sub_id) {
  card(card_body(
    div(class = "lead-q", title),
    div(class = "stat-num", textOutput(value_id, inline = TRUE)),
    div(class = "stat-sub", textOutput(sub_id, inline = TRUE))
  ))
}

model_settings <- tagList(
  h6("Quick presets"),
  div(
    actionButton(
      "preset_improved",
      "Improved setup",
      class = "btn-sm btn-outline-primary"
    )
  ),
  accordion(
    open = c("Data", "Random forest"),
    accordion_panel(
      "Data",
      checkboxInput(
        "include_unknown",
        "Keep the 'Unknown Risk' class (Data Deficient, Not Evaluated, Extinct)",
        TRUE
      ),
      sliderInput(
        "min_measured",
        "Only use animals with at least this many measured traits",
        min = 0,
        max = 6,
        value = 0,
        step = 1
      ),
      sliderInput(
        "train_frac",
        "Training share (rest is the test set)",
        0.5,
        0.9,
        0.8,
        0.05
      ),
      numericInput("seed", "Random seed", 42, min = 1, step = 1)
    ),
    accordion_panel(
      "Features",
      checkboxGroupInput(
        "features",
        NULL,
        choices = setNames(
          c(NUMERIC_TRAITS, CATEGORICAL_FEATURES),
          FEATURE_LABELS[c(NUMERIC_TRAITS, CATEGORICAL_FEATURES)]
        ),
        selected = c(NUMERIC_TRAITS, CATEGORICAL_FEATURES)
      ),
      radioButtons(
        "class_feature",
        "Taxonomic class encoding",
        c(
          "Mammal vs. other (original)" = "binary",
          "Six groups (birds, mammals, reptiles, amphibians, snails, other)" = "group"
        )
      ),
      checkboxInput(
        "add_n_measured",
        "Add '# traits measured' as a feature",
        FALSE
      )
    ),
    accordion_panel(
      "Class imbalance",
      radioButtons(
        "balance",
        NULL,
        c(
          "No adjustment (original)" = "none",
          "Balanced class weights" = "balanced"
        )
      ),
      div(
        class = "muted small",
        "Balanced weights make each rare animal count more during training, so the forest stops ignoring the small classes."
      )
    ),
    accordion_panel(
      "Random forest",
      sliderInput("num_trees", "Number of trees (B)", 10, 1000, 100, step = 10),
      sliderInput(
        "mtry",
        "Features tried at each split (mtry)",
        1,
        11,
        3,
        step = 1
      ),
      sliderInput(
        "max_depth",
        "Max tree depth (0 = unlimited)",
        0,
        30,
        15,
        step = 1
      ),
      sliderInput("min_node_size", "Min animals per leaf", 1, 50, 1, step = 1)
    )
  )
)

ui <- page_navbar(
  id = "nav",
  fillable = FALSE,
  title = "Animal Conservation Risk Explorer",
  theme = theme,
  header = tags$head(tags$style(HTML(css))),
  sidebar = sidebar(
    width = 340,
    conditionalPanel(
      "['model','compare','predict'].includes(input.nav)",
      model_settings
    ),
    conditionalPanel(
      "!['model','compare','predict'].includes(input.nav)",
      h6("About this app"),
      p(
        class = "muted",
        "My goal was to predict how threatened an animal is from basic biology like weight, length, lifespan, population size, diet and taxonomic class."
      ),
      p(
        class = "muted",
        HTML(
          "Head to the 'Train a model' to change the random forest's settings and see how the results respond."
        )
      )
    )
  ),

  # Overview
  nav_panel(
    "Overview",
    value = "overview",
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      card(card_body(
        div(class = "lead-q", "Animals with a status"),
        div(class = "stat-num", fmt_n(nrow(animals))),
        div(class = "stat-sub", "of 29,357 in the raw Kaggle file")
      )),
      card(card_body(
        div(class = "lead-q", "Have a measured weight"),
        div(class = "stat-num", pct(mean(!is.na(animals$Weight)), 0)),
        div(class = "stat-sub", "the best-covered body trait")
      )),
      card(card_body(
        div(class = "lead-q", "Original model accuracy"),
        div(class = "stat-num", pct(findings$original$metrics$accuracy)),
        div(
          class = "stat-sub",
          paste(
            "always guessing 'Low Risk' gets",
            pct(findings$original$baseline$accuracy)
          )
        )
      )),
      card(card_body(
        div(class = "lead-q", "Balanced accuracy, improved"),
        div(
          class = "stat-num",
          pct(findings$improved$metrics$balanced_accuracy)
        ),
        div(
          class = "stat-sub",
          paste(
            "up from",
            pct(findings$original$metrics$balanced_accuracy),
            "(25% = random guessing)"
          )
        )
      ))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("What data I collected"),
        card_body(
          p(
            "I used the ",
            tags$a(
              "Animal Planet dataset on Kaggle",
              href = paste0(
                "https://www.kaggle.com/datasets/",
                "lainguyn123/animal-planet"
              ),
              target = "_blank"
            ),
            ", which has 29,357 animal species scraped from an animal encyclopedia. Each row includes taxonomy (class, order, family), 
            physical traits (population size, life span, top speed, weight, height, length), diet, and the species' IUCN Red List status."
          ),
          p(
            "After parsing the text values into numbers (for example \"16-60 kg\" became 38 kg, the midpoint, and every unit 
          was converted to kg, metres, km/h or years), I kept the ",
            fmt_n(nrow(animals)),
            " animals that have a conservation status. I grouped the statuses into the four risk categories from my original project:"
          ),
          tags$ul(
            tags$li(
              tags$b("High Risk:"),
              " Critically Endangered and Endangered"
            ),
            tags$li(tags$b("Medium Risk:"), " Vulnerable and Near Threatened"),
            tags$li(tags$b("Low Risk:"), " Least Concern"),
            tags$li(
              tags$b("Unknown Risk:"),
              " Data Deficient, Not Evaluated, and Extinct / Extinct in the Wild"
            )
          )
        )
      ),
      card(
        card_header("Why this topic matters to me"),
        card_body(
          p(
            "Formal Red List assessments take a lot of time and expert effort, and thousands of species are still listed as Data Deficient. 
          I wanted to know whether simple, easy-to-collect biological traits could act as an early warning, 
          flagging species that are probably at risk before anyone has formally assessed them."
          ),
          p(
            "I have always been interested in conservation, if I did not study data science and computer science I probably would be exploring that field of work.
            For my senior capstone (MQP), I was apart of a project that used machine learning to predict shark species from their DNA melting curve graphs. 
            Since I do not have a background in wildlife biology, I wanted to apply the skills I do have to that field."
          ),
        )
      )
    ),
    card(
      card_header("How I analyzed the data"),
      card_body(
        p(
          "I trained a ",
          tags$b("random forest classifier"),
          " (R package ",
          tags$code("ranger"),
          ") to predict the risk category from 10 features: the six numeric traits plus taxonomic class, diet type, a size category (from weight), and a population band (from population size). Missing traits are filled with the training-set median. I split the data 80/20 into stratified training and test sets and judged the model on the held-out test set. I compare it with a decision tree, multinomial logistic regression, k-nearest neighbors, and a \"just guess the most common class\" baseline. The math is on the ",
          tags$b("How it works"),
          " tab."
        ),
        p(
          "When I ported the project, I found and fixed three problems in my original pipeline:"
        ),
        tags$ol(
          tags$li(
            tags$b("A labeling bug."),
            " The raw data spells it \"Critically endangered (CR)\" (lower-case e), but my original mapping looked for \"Critically Endangered\", so all ",
            fmt_n(sum(animals$Status_Code == "CR")),
            " critically endangered animals were labeled Unknown Risk",
            ". The most threatened animals were in the wrong class. I now match on the two-letter IUCN code."
          ),
          tags$li(
            tags$b("Shifted taxonomy rows."),
            " About 380 subspecies rows (e.g. Bengal tiger, Mountain gorilla) had their taxonomy shifted two columns, so their class read \"Chordata\" and they were counted as non-mammals. I now recover the real class from later in the row."
          ),
          tags$li(
            tags$b("Leakage in imputation."),
            " The medians used to fill in missing values were computed on the full dataset before the train/test split. They now come from the training rows only."
          )
        )
      )
    ),
    card(
      card_header("What I found"),
      card_body(
        uiOutput("findings_text"),
        layout_columns(
          col_widths = c(6, 6),
          div(
            h6("Test-set results: original vs. improved setup"),
            tableOutput("findings_table"),
            p(
              class = "muted small",
              "The improved setup uses a smaller, better-documented subset with three classes, so plain accuracy isn't directly comparable. Balanced accuracy and macro F1, judged against their random-guess levels, are the fairer comparison."
            )
          ),
          div(
            h6("Recall by risk class (share of each class the model catches)"),
            plotlyOutput("findings_recall", height = "300px")
          )
        )
      )
    )
  ),

  # Explore
  nav_panel(
    "Explore data",
    value = "explore",
    layout_columns(
      col_widths = c(5, 7),
      card(
        card_header("How much of each trait is actually measured?"),
        plotlyOutput("missing_plot", height = "300px"),
        card_footer(
          class = "muted small",
          "Everything not measured gets filled with the median, so most animals look identical to the model."
        )
      ),
      card(
        card_header("Conservation status of all animals"),
        plotlyOutput("status_plot", height = "300px"),
        card_footer(
          class = "muted small",
          "Bars are colored by the risk category each status is grouped into."
        )
      )
    ),
    layout_columns(
      col_widths = c(5, 7),
      card(
        card_header("Does a trait differ by risk category?"),
        card_body(
          selectInput(
            "explore_trait",
            NULL,
            choices = setNames(NUMERIC_TRAITS, TRAIT_LABELS),
            selected = "Weight"
          ),
          checkboxInput("explore_log", "Log scale", TRUE),
          plotlyOutput("trait_box", height = "330px"),
          div(
            class = "muted small",
            "Only animals where this trait was actually measured are shown (no imputed values)."
          )
        )
      ),
      card(
        card_header(HTML("Flow: Class &rarr; Diet &rarr; Size &rarr; Risk")),
        card_body(
          checkboxInput(
            "sankey_measured",
            "Only animals with a measured weight (otherwise ~88% become 'Tiny' through imputation)",
            TRUE
          ),
          plotlyOutput("sankey", height = "400px")
        )
      )
    ),
    card(
      card_header("Browse the cleaned data"),
      card_body(fillable = FALSE, DTOutput("data_table"))
    )
  ),

  # Model
  nav_panel(
    "Train a model",
    value = "model",
    uiOutput("model_alert"),
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      stat_card("Test accuracy", "m_acc", "m_acc_sub"),
      stat_card("Balanced accuracy", "m_bacc", "m_bacc_sub"),
      stat_card("Macro F1", "m_f1", "m_f1_sub"),
      stat_card("Animals used", "m_n", "m_n_sub")
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header(
          div(
            class = "d-flex justify-content-between align-items-center",
            span("Confusion matrix (test set)"),
            radioButtons(
              "cm_mode",
              NULL,
              c("Row %" = "pct", "Counts" = "n"),
              inline = TRUE
            )
          )
        ),
        plotlyOutput("cm_plot", height = "340px"),
        card_footer(
          class = "muted small",
          "Rows = true class, columns = predicted class. A good model has a strong diagonal."
        )
      ),
      card(
        card_header("Feature importance (mean decrease in Gini impurity)"),
        plotlyOutput("imp_plot", height = "340px")
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("Per-class precision, recall and F1"),
        tableOutput("class_table")
      ),
      card(
        card_header(
          div(
            class = "d-flex justify-content-between align-items-center",
            span("Run log"),
            div(
              actionButton(
                "log_run",
                "Save run",
                class = "btn-sm btn-primary"
              ),
              actionButton(
                "clear_log",
                "Clear",
                class = "btn-sm btn-outline-secondary"
              )
            )
          )
        ),
        DTOutput("run_log")
      )
    )
  ),

  # Compare
  nav_panel(
    "Compare models",
    value = "compare",
    card(
      card_header(div(
        class = "d-flex justify-content-between align-items-center",
        span("Same data, same split, five approaches"),
        actionButton(
          "run_compare",
          "Re-run with current settings",
          class = "btn-sm btn-primary"
        )
      )),
      card_body(
        p(
          class = "muted",
          "This uses the settings in the sidebar. The decision tree and logistic regression respect the class-weight setting. k-NN can't use weights, so it's trained as-is. Numeric traits are log-transformed and standardized for logistic regression and k-NN, which (unlike trees) are sensitive to scale."
        ),
        plotlyOutput("compare_plot", height = "360px"),
        tableOutput("compare_table")
      )
    )
  ),

  # Predict
  nav_panel(
    "Predict",
    value = "predict",
    layout_columns(
      col_widths = c(5, 7),
      card(
        card_header("Describe an animal"),
        card_body(
          selectizeInput(
            "pick_animal",
            "Start from a real animal (optional)",
            choices = NULL,
            options = list(
              placeholder = "Type a name, e.g. 'African elephant'"
            ),
          ),
          p(
            class = "muted small",
            "Leave a box empty if the trait is unknown. It will be filled with the training median, just like during training."
          ),
          layout_columns(
            col_widths = c(6, 6),
            numericInput(
              "p_Population_Size",
              TRAIT_LABELS[["Population_Size"]],
              5000,
              min = 0
            ),
            numericInput(
              "p_Life_Span",
              TRAIT_LABELS[["Life_Span"]],
              20,
              min = 0
            ),
            numericInput(
              "p_Top_Speed",
              TRAIT_LABELS[["Top_Speed"]],
              NA,
              min = 0
            ),
            numericInput("p_Weight", TRAIT_LABELS[["Weight"]], 300, min = 0),
            numericInput("p_Height", TRAIT_LABELS[["Height"]], NA, min = 0),
            numericInput("p_Length", TRAIT_LABELS[["Length"]], 3, min = 0),
            selectInput(
              "p_Class_Group",
              "Taxonomic class",
              c(
                "Mammalia",
                "Aves",
                "Reptilia",
                "Amphibia",
                "Gastropoda",
                "Other"
              )
            ),
            selectInput(
              "p_Diet_Type",
              "Diet",
              c("Herbivore", "Carnivore", "Omnivore", "Unknown")
            )
          )
        )
      ),
      card(
        card_header("Model prediction"),
        card_body(
          uiOutput("pred_summary"),
          plotlyOutput("pred_plot", height = "260px"),
          uiOutput("pred_details")
        )
      )
    )
  ),

  # Method
  nav_panel(
    "How it works",
    value = "method",
    withMathJax(),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("1. Decision trees and Gini impurity"),
        card_body(
          p(
            "A classification tree splits the data again and again with yes/no questions such as \\(\\text{Weight} < 12\\text{ kg}\\). At each node it picks the split that makes the child nodes as ",
            tags$i("pure"),
            " as possible. Purity is measured with the Gini impurity of a node \\(t\\):"
          ),
          p("$$G(t) = 1 - \\sum_{k=1}^{K} p_{k}(t)^2$$"),
          p(
            "where \\(p_k(t)\\) is the share of animals in node \\(t\\) that belong to risk class \\(k\\). \\(G = 0\\) when every animal in the node is in one class. A split \\(s\\) sends \\(n_L\\) animals left and \\(n_R\\) right, and the tree picks the split with the largest impurity decrease:"
          ),
          p(
            "$$\\Delta G(s,t) = G(t) - \\frac{n_L}{n_t}G(t_L) - \\frac{n_R}{n_t}G(t_R)$$"
          ),
          p(
            "A single deep tree has low bias but very high variance: small changes in the data produce a very different tree."
          )
        )
      ),
      card(
        card_header("2. From one tree to a forest"),
        card_body(
          p(
            tags$b("Bagging:"),
            " each of the \\(B\\) trees is grown on a bootstrap sample (\\(n\\) rows drawn with replacement). ",
            tags$b("Random feature subsets:"),
            " at every split a tree may only consider \\(m_{try}\\) randomly chosen features, which decorrelates the trees."
          ),
          p(
            "For a test animal \\(x\\), each tree \\(b\\) returns class proportions \\(\\hat p_{b,k}(x)\\) from its leaf. The forest averages them and predicts the most likely class:"
          ),
          p(
            "$$\\hat p_k(x)=\\frac{1}{B}\\sum_{b=1}^{B}\\hat p_{b,k}(x),\\qquad \\hat y(x)=\\arg\\max_k \\hat p_k(x)$$"
          ),
          p(
            "Why it works: if each tree has variance \\(\\sigma^2\\) and pairwise correlation \\(\\rho\\), the average has variance"
          ),
          p(
            "$$\\operatorname{Var}\\Big(\\tfrac{1}{B}\\textstyle\\sum_b T_b\\Big)=\\rho\\sigma^2+\\frac{1-\\rho}{B}\\sigma^2$$"
          ),
          p(
            "More trees shrink the second term. A smaller \\(m_{try}\\) lowers \\(\\rho\\) and so shrinks the first. ",
            " Max depth and ",
            " min animals per leaf limit how far each tree can overfit."
          )
        )
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("3. Class imbalance and weights"),
        card_body(
          p(
            "About 64% of the animals are Low Risk, so a forest that always says \"Low Risk\" already scores ~64% accuracy. Because of that, accuracy alone is misleading here."
          ),
          p(
            "With balanced class weights ",
            "(where each class is weighted inversely to its frequency)",
            ", animal \\(i\\) in class \\(k\\) gets weight \\(w_i \\propto 1/n_k\\). These weights change how often an animal is drawn into each bootstrap sample, so every class carries the same total weight during training."
          ),
          p(
            " Feature importance is the total Gini decrease \\(\\Delta G\\) a feature produces, summed over all splits that use it, weighted by node size, and averaged over the trees."
          ),
          p(
            tags$b("Scaling:"),
            " my first version standardized the features before the forest. Trees only compare a feature with a threshold, so they are unaffected by monotone rescaling. I dropped that step for the forest and kept it only for logistic regression and k-NN."
          )
        )
      ),
      card(
        card_header("4. How I evaluate"),
        card_body(
          p(
            "All metrics come from the held-out test set. With \\(TP_k\\), \\(FP_k\\), \\(FN_k\\) counted for each class \\(k\\):"
          ),
          p(
            "$$\\text{Precision}_k=\\frac{TP_k}{TP_k+FP_k},\\quad \\text{Recall}_k=\\frac{TP_k}{TP_k+FN_k},\\quad F1_k=\\frac{2\\,P_k R_k}{P_k+R_k}$$"
          ),
          p(
            "$$\\text{Balanced accuracy}=\\frac{1}{K}\\sum_k \\text{Recall}_k,\\qquad \\text{Macro F1}=\\frac{1}{K}\\sum_k F1_k$$"
          ),
          p(
            "Balanced accuracy is 1/K for random guessing (25% with four classes, 33% with three). Unlike plain accuracy, it does not reward ignoring the rare, threatened classes. I always show the majority-class baseline next to the accuracy."
          ),
          p(
            "The split is stratified",
            ", so each risk class appears in the same proportion in the training and test sets."
          )
        )
      )
    )
  ),
  nav_spacer(),
  nav_item(tags$a(
    "Data source",
    href = "https://www.kaggle.com/datasets/lainguyn123/animal-planet",
    target = "_blank"
  ))
)

# server 
server <- function(input, output, session) {
  # presets
  apply_preset <- function(p) {
    updateCheckboxInput(session, "include_unknown", value = p$include_unknown)
    updateSliderInput(session, "min_measured", value = p$min_measured)
    updateRadioButtons(session, "class_feature", selected = p$class_feature)
    updateCheckboxInput(session, "add_n_measured", value = p$add_n_measured)
    updateRadioButtons(session, "balance", selected = p$balance)
    updateSliderInput(session, "train_frac", value = p$train_frac)
    updateNumericInput(session, "seed", value = p$seed)
    updateCheckboxGroupInput(session, "features", selected = p$features)
    updateSliderInput(session, "num_trees", value = p$num_trees)
    updateSliderInput(session, "mtry", value = p$mtry)
    updateSliderInput(session, "max_depth", value = p$max_depth)
    updateSliderInput(session, "min_node_size", value = p$min_node_size)
  }
  observeEvent(input$preset_original, apply_preset(PRESET_ORIGINAL))
  observeEvent(input$preset_improved, apply_preset(PRESET_IMPROVED))

  # keep mtry within the number of features
  observe({
    p <- length(input$features) + isTRUE(input$add_n_measured)
    updateSliderInput(
      session,
      "mtry",
      max = max(1, p),
      value = min(isolate(input$mtry), max(1, p))
    )
  })

  params <- reactive({
    list(
      include_unknown = input$include_unknown,
      min_measured = input$min_measured,
      class_feature = input$class_feature,
      add_n_measured = input$add_n_measured,
      balance = input$balance,
      train_frac = input$train_frac,
      seed = if (is.na(input$seed)) 42 else input$seed,
      features = input$features %||% character(0),
      num_trees = input$num_trees,
      mtry = input$mtry,
      max_depth = input$max_depth,
      min_node_size = input$min_node_size
    )
  }) |>
    debounce(600)

  experiment <- reactive({
    p <- params()
    validate(need(
      length(p$features) > 0,
      "Pick at least one feature in the sidebar."
    ))
    res <- tryCatch(run_experiment(animals, p), error = function(e) e)
    validate(need(
      !inherits(res, "error"),
      if (inherits(res, "error")) conditionMessage(res)
    ))
    res
  })

  # -------- Overview findings
  output$findings_text <- renderUI({
    o <- findings$original
    im <- findings$improved
    o_rec <- setNames(o$metrics$per_class$Recall, o$metrics$per_class$Class)
    tagList(
      div(
        class = "callout",
        ("My original model was not much better than guessing. "),
        sprintf(
          "With the original setup (median-imputed traits, no class weights) the random forest scores %s test accuracy, but always predicting \"Low Risk\" scores %s. It catches only %s of High Risk and %s of Medium Risk animals.",
          pct(o$metrics$accuracy),
          pct(o$baseline$accuracy),
          pct(o_rec[["High Risk"]]),
          pct(o_rec[["Medium Risk"]])
        )
      ),
      p(sprintf(
        "%s of animals have no population size, %s have no life span, and %s have no weight. After median imputation, most animals have identical feature values, so there is nothing for the model to learn from them.",
        pct(mean(is.na(animals$Population_Size)), 0),
        pct(mean(is.na(animals$Life_Span)), 0),
        pct(mean(is.na(animals$Weight)), 0)
      )),
      div(
        class = "callout good",
        ("When real measurements exist, there is real signal. "),
        sprintf(
          "Restricting to the %s animals with at least 3 measured traits, dropping the Unknown class, using balanced class weights and the six-group class feature raises balanced accuracy from %s to %s and macro F1 from %s to %s. Accuracy is %s against a %s majority baseline.",
          fmt_n(im$n_train + im$n_test),
          pct(o$metrics$balanced_accuracy),
          pct(im$metrics$balanced_accuracy),
          pct(o$metrics$macro_f1),
          pct(im$metrics$macro_f1),
          pct(im$metrics$accuracy),
          pct(im$baseline$accuracy)
        )
      ),
      p(sprintf(
        "The most important features in the improved model are %s. The trade-off is that the improved model only applies to well-documented animals. For the %s of species with no measured traits at all, these features can't tell us much, and that is a finding in itself.",
        paste(FEATURE_LABELS[names(im$importance)[1:3]], collapse = ", "),
        pct(mean(animals$N_Measured == 0), 0)
      ))
    )
  })

  output$findings_table <- renderTable(
    {
      row <- function(r, nm) {
        data.frame(
          Setup = nm,
          Animals = fmt_n(r$n_train + r$n_test),
          Accuracy = pct(r$metrics$accuracy),
          `Majority baseline` = pct(r$baseline$accuracy),
          `Balanced acc.` = pct(r$metrics$balanced_accuracy),
          `Macro F1` = pct(r$metrics$macro_f1),
          check.names = FALSE
        )
      }
      rbind(
        row(findings$original, "Original"),
        row(findings$improved, "Improved")
      )
    },
    striped = TRUE,
    spacing = "s",
    width = "100%"
  )

  output$findings_recall <- renderPlotly({
    pc <- function(r, nm) {
      transform(r$metrics$per_class[, c("Class", "Recall")], Setup = nm)
    }
    df <- rbind(
      pc(findings$original, "Original"),
      pc(findings$improved, "Improved")
    )
    df$Class <- factor(df$Class, levels = RISK_LEVELS)
    plot_ly(
      df,
      x = ~Class,
      y = ~Recall,
      color = ~Setup,
      colors = c(Improved = SERIES[1], Original = "#a9a8a2"),
      type = "bar",
      text = ~ pct(Recall, 0),
      textposition = "outside",
      textfont = list(color = INK_2),
      hovertemplate = "%{x}<br>%{fullData.name}: %{y:.1%}<extra></extra>"
    ) |>
      style_plot(
        barmode = "group",
        bargap = 0.35,
        yaxis = axis("", tickformat = ".0%", range = c(0, 1.12)),
        xaxis = axis(""),
        legend = list(orientation = "h", y = 1.12)
      )
  })

  # Explore
  output$missing_plot <- renderPlotly({
    df <- data.frame(
      Trait = TRAIT_LABELS[NUMERIC_TRAITS],
      Measured = colMeans(!is.na(animals[NUMERIC_TRAITS]))
    )
    df <- df[order(df$Measured), ]
    df$Trait <- factor(df$Trait, levels = df$Trait)
    plot_ly(
      df,
      y = ~Trait,
      x = ~Measured,
      type = "bar",
      orientation = "h",
      marker = list(color = SERIES[1]),
      text = ~ pct(Measured),
      textposition = "outside",
      textfont = list(color = INK_2),
      hovertemplate = "%{y}: %{x:.1%} measured<extra></extra>"
    ) |>
      style_plot(
        xaxis = axis(
          "Share of animals with a value",
          tickformat = ".0%",
          range = c(0, 0.16)
        ),
        yaxis = axis(""),
        bargap = 0.4
      )
  })

  output$status_plot <- renderPlotly({
    tb <- as.data.frame(
      table(Status = animals$Status),
      stringsAsFactors = FALSE
    )
    risk_of <- tapply(
      as.character(animals$Risk_Category),
      animals$Status,
      `[`,
      1
    )
    tb$Risk <- factor(risk_of[tb$Status], levels = RISK_LEVELS)
    tb$Status <- factor(tb$Status, levels = STATUS_LEVELS)
    plot_ly(
      tb,
      x = ~Status,
      y = ~Freq,
      color = ~Risk,
      colors = RISK_COLORS,
      type = "bar",
      text = ~ fmt_n(Freq),
      textposition = "outside",
      textfont = list(color = INK_2),
      cliponaxis = FALSE,
      hovertemplate = "%{x}<br>%{y:,} animals<extra>%{fullData.name}</extra>"
    ) |>
      style_plot(
        xaxis = axis("", tickangle = -30),
        yaxis = axis("Animals (log scale)", type = "log", dtick = 1),
        legend = list(orientation = "h", y = 1.15),
        bargap = 0.3
      )
  })

  output$trait_box <- renderPlotly({
    v <- input$explore_trait
    df <- animals[
      !is.na(animals[[v]]) & animals[[v]] > 0,
      c(v, "Risk_Category", "Name")
    ]
    names(df)[1] <- "value"
    counts <- table(df$Risk_Category)
    df$Label <- factor(
      paste0(
        df$Risk_Category,
        "\n(n=",
        counts[as.character(df$Risk_Category)],
        ")"
      ),
      levels = paste0(names(counts), "\n(n=", counts, ")")
    )
    plot_ly(
      df,
      x = ~Label,
      y = ~value,
      color = ~Risk_Category,
      colors = RISK_COLORS,
      type = "box",
      boxpoints = "outliers",
      text = ~Name,
      marker = list(size = 4, opacity = 0.5),
      line = list(width = 1.5),
      hovertemplate = "%{text}: %{y:,.3g}<extra></extra>"
    ) |>
      style_plot(
        showlegend = FALSE,
        xaxis = axis(""),
        yaxis = axis(
          TRAIT_LABELS[[v]],
          type = if (input$explore_log) "log" else "linear"
        )
      )
  })

  output$sankey <- renderPlotly({
    d <- animals
    w <- d$Weight
    if (input$sankey_measured) {
      d <- d[!is.na(w), ]
    } else {
      d$Weight[is.na(w)] <- median(w, na.rm = TRUE)
    }
    s <- data.frame(
      Class = d$Class_Category,
      Diet = paste("Diet:", d$Diet_Type),
      Size = paste("Size:", size_category(d$Weight)),
      Risk = as.character(d$Risk_Category)
    )
    flows <- rbind(
      setNames(
        aggregate(list(n = rep(1, nrow(s))), s[c("Class", "Diet")], sum),
        c("from", "to", "n")
      ),
      setNames(
        aggregate(list(n = rep(1, nrow(s))), s[c("Diet", "Size")], sum),
        c("from", "to", "n")
      ),
      setNames(
        aggregate(list(n = rep(1, nrow(s))), s[c("Size", "Risk")], sum),
        c("from", "to", "n")
      )
    )
    nodes <- unique(c(flows$from, flows$to))
    node_col <- ifelse(
      nodes %in% names(RISK_COLORS),
      RISK_COLORS[nodes],
      "#8fa8c8"
    )
    hex_a <- function(h, a) {
      r <- col2rgb(h)
      sprintf("rgba(%d,%d,%d,%.2f)", r[1], r[2], r[3], a)
    }
    link_col <- ifelse(
      flows$to %in% names(RISK_COLORS),
      vapply(RISK_COLORS[flows$to], hex_a, "", a = 0.35),
      "rgba(143,168,200,0.25)"
    )
    plot_ly(
      type = "sankey",
      arrangement = "snap",
      node = list(
        label = nodes,
        color = node_col,
        pad = 14,
        thickness = 16,
        line = list(color = "white", width = 0.5)
      ),
      link = list(
        source = match(flows$from, nodes) - 1,
        target = match(flows$to, nodes) - 1,
        value = flows$n,
        color = link_col
      )
    ) |>
      style_plot()
  })

  output$data_table <- renderDT({
    df <- animals[, c(
      "Name",
      "Species",
      "Class",
      "Order",
      "Family",
      "Status",
      "Risk_Category",
      NUMERIC_TRAITS,
      "Diet_Type",
      "N_Measured"
    )]
    names(df) <- c(
      "Name",
      "Species",
      "Class",
      "Order",
      "Family",
      "IUCN status",
      "Risk",
      TRAIT_LABELS[NUMERIC_TRAITS],
      "Diet",
      "# measured"
    )
    datatable(
      df,
      filter = "top",
      rownames = FALSE,
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        order = list(list(14, "desc"))
      )
    ) |>
      formatRound(TRAIT_LABELS[NUMERIC_TRAITS], digits = 2)
  })

  # Model tab
  output$model_alert <- renderUI({
    r <- experiment()
    gap <- r$metrics$accuracy - r$baseline$accuracy
    if (
      gap < 0.01 &&
        r$metrics$balanced_accuracy < 1 / length(levels(r$truth)) + 0.05
    ) {
      div(
        class = "callout",
        tags$b("Note: "),
        sprintf(
          "This model is barely beating \"always guess %s\" (%s). Check its recall on the threatened classes below. Try out balanced class weights or only using animals with measured traits.",
          r$baseline$class,
          pct(r$baseline$accuracy)
        )
      )
    }
  })
  output$m_acc <- renderText(pct(experiment()$metrics$accuracy))
  output$m_acc_sub <- renderText(paste0(
    "majority baseline ",
    pct(experiment()$baseline$accuracy)
  ))
  output$m_bacc <- renderText(pct(experiment()$metrics$balanced_accuracy))
  output$m_bacc_sub <- renderText(paste0(
    "random guessing = ",
    pct(1 / length(levels(experiment()$truth)), 0)
  ))
  output$m_f1 <- renderText(pct(experiment()$metrics$macro_f1))
  output$m_f1_sub <- renderText("average F1 across classes")
  output$m_n <- renderText(fmt_n(experiment()$n_train + experiment()$n_test))
  output$m_n_sub <- renderText(sprintf(
    "%s train / %s test",
    fmt_n(experiment()$n_train),
    fmt_n(experiment()$n_test)
  ))

  output$cm_plot <- renderPlotly({
    r <- experiment()
    cm <- unclass(r$metrics$confusion)
    rowp <- sweep(cm, 1, pmax(rowSums(cm), 1), "/")
    z <- if (input$cm_mode == "pct") rowp else cm
    lbl <- if (input$cm_mode == "pct") {
      matrix(pct(rowp, 0), nrow(cm))
    } else {
      matrix(fmt_n(cm), nrow(cm))
    }
    lv <- rownames(cm)
    ann <- expand.grid(i = seq_along(lv), j = seq_along(lv))
    ann_list <- lapply(seq_len(nrow(ann)), function(k) {
      i <- ann$i[k]
      j <- ann$j[k]
      list(
        x = lv[j],
        y = lv[i],
        text = lbl[i, j],
        showarrow = FALSE,
        font = list(color = INK, size = 13)
      )
    })
    plot_ly(
      x = lv,
      y = lv,
      z = z,
      type = "heatmap",
      colorscale = list(c(0, "#f2f6fc"), c(1, "#FFC8D2")),
      showscale = FALSE,
      customdata = cm,
      xgap = 2,
      ygap = 2,
      hovertemplate = "Actual %{y} &#8594; predicted %{x}<br>%{customdata:,} animals<extra></extra>"
    ) |>
      style_plot(
        annotations = ann_list,
        xaxis = axis("Predicted", side = "top", showgrid = FALSE),
        yaxis = axis("Actual", autorange = "reversed", showgrid = FALSE)
      )
  })

  output$imp_plot <- renderPlotly({
    imp <- experiment()$importance
    df <- data.frame(
      Feature = FEATURE_LABELS[names(imp)],
      Importance = imp / sum(imp)
    )
    df <- df[order(df$Importance), ]
    df$Feature <- factor(df$Feature, levels = df$Feature)
    plot_ly(
      df,
      y = ~Feature,
      x = ~Importance,
      type = "bar",
      orientation = "h",
      marker = list(color = SERIES[1]),
      hovertemplate = "%{y}: %{x:.1%} of total<extra></extra>"
    ) |>
      style_plot(
        xaxis = axis("Share of total impurity decrease", tickformat = ".0%"),
        yaxis = axis(""),
        bargap = 0.35
      )
  })

  output$class_table <- renderTable(
    {
      pc <- experiment()$metrics$per_class
      data.frame(
        Class = pc$Class,
        `Test animals` = fmt_n(pc$Support),
        Precision = ifelse(is.na(pc$Precision), "-", pct(pc$Precision)),
        Recall = pct(pc$Recall),
        F1 = pct(pc$F1),
        check.names = FALSE
      )
    },
    striped = TRUE,
    spacing = "s",
    width = "100%"
  )

  run_log <- reactiveVal(data.frame())
  observeEvent(input$log_run, {
    r <- experiment()
    p <- r$params
    row <- data.frame(
      Run = nrow(run_log()) + 1,
      Rows = sprintf(
        "%s%s",
        if (p$include_unknown) "4 classes" else "3 classes",
        if (p$min_measured > 0) {
          paste0(", >=", p$min_measured, " traits")
        } else {
          ""
        }
      ),
      Weights = p$balance,
      Class = p$class_feature,
      Features = length(r$features),
      Trees = p$num_trees,
      mtry = min(p$mtry, length(r$features)),
      Depth = ifelse(p$max_depth == 0, "none", p$max_depth),
      Leaf = p$min_node_size,
      Accuracy = round(r$metrics$accuracy, 3),
      Baseline = round(r$baseline$accuracy, 3),
      `Bal. acc` = round(r$metrics$balanced_accuracy, 3),
      `Macro F1` = round(r$metrics$macro_f1, 3),
      check.names = FALSE
    )
    run_log(rbind(run_log(), row))
  })
  observeEvent(input$clear_log, run_log(data.frame()))
  output$run_log <- renderDT({
    validate(need(
      nrow(run_log()) > 0,
      "Click 'Save this run' to record the current settings and scores, then change something and save again."
    ))
    datatable(
      run_log(),
      rownames = FALSE,
      options = list(
        dom = "t",
        pageLength = 50,
        scrollX = TRUE,
        order = list(list(0, "desc"))
      )
    )
  })

  # Compare tab
  comparison <- reactive({
    p <- params()
    validate(need(
      length(p$features) > 0,
      "Pick at least one feature in the sidebar."
    ))
    withProgress(message = "Training five models...", value = 0.3, {
      res <- tryCatch(compare_models(animals, p), error = function(e) e)
    })
    validate(need(
      !inherits(res, "error"),
      if (inherits(res, "error")) conditionMessage(res)
    ))
    res
  }) |>
    bindEvent(input$run_compare, ignoreNULL = FALSE)

  output$compare_plot <- renderPlotly({
    cmp <- comparison()
    long <- data.frame(
      Model = rep(cmp$Model, 3),
      Metric = rep(
        c("Accuracy", "Balanced accuracy", "Macro F1"),
        each = nrow(cmp)
      ),
      Value = c(cmp$Accuracy, cmp$`Balanced accuracy`, cmp$`Macro F1`)
    )
    long$Model <- factor(long$Model, levels = cmp$Model)
    long$Metric <- factor(
      long$Metric,
      levels = c("Accuracy", "Balanced accuracy", "Macro F1")
    )
    plot_ly(
      long,
      x = ~Model,
      y = ~Value,
      color = ~Metric,
      colors = SERIES,
      type = "bar",
      text = ~ pct(Value, 0),
      textposition = "outside",
      textfont = list(color = INK_2),
      cliponaxis = FALSE,
      hovertemplate = "%{x}<br>%{fullData.name}: %{y:.1%}<extra></extra>"
    ) |>
      style_plot(
        barmode = "group",
        bargap = 0.3,
        yaxis = axis("", tickformat = ".0%", range = c(0, 1.08)),
        xaxis = axis(""),
        legend = list(orientation = "h", y = 1.12)
      )
  })
  output$compare_table <- renderTable(
    {
      cmp <- comparison()
      cmp[-1] <- lapply(cmp[-1], pct)
      cmp
    },
    striped = TRUE,
    spacing = "s",
    width = "100%"
  )

  # Predict tab
  has_common <- !is.na(animals$Species) & animals$Name != animals$Species
  labels <- ifelse(
    has_common,
    paste0(animals$Name, " (", animals$Species, ")"),
    animals$Name
  )
  ord <- order(!has_common, animals$Name) # common names first, then A-Z
  updateSelectizeInput(
    session,
    "pick_animal",
    server = TRUE,
    choices = c("", setNames(animals$Name[ord], labels[ord])),
    selected = ""
  )
  observeEvent(input$pick_animal, {
    req(nzchar(input$pick_animal))
    a <- animals[animals$Name == input$pick_animal, ][1, ]
    for (v in NUMERIC_TRAITS) {
      updateNumericInput(session, paste0("p_", v), value = signif(a[[v]], 4))
    }
    updateSelectInput(session, "p_Class_Group", selected = a$Class_Group)
    updateSelectInput(session, "p_Diet_Type", selected = a$Diet_Type)
  })

  prediction <- reactive({
    r <- experiment()
    traits <- lapply(setNames(NUMERIC_TRAITS, NUMERIC_TRAITS), function(v) {
      x <- input[[paste0("p_", v)]]
      if (is.null(x) || is.na(x)) NA_real_ else x
    })
    traits$Class_Group <- input$p_Class_Group
    traits$Diet_Type <- input$p_Diet_Type
    out <- predict_animal(r, traits)
    out$imputed <- NUMERIC_TRAITS[vapply(
      traits[NUMERIC_TRAITS],
      is.na,
      logical(1)
    )]
    out
  })

  output$pred_summary <- renderUI({
    pr <- prediction()
    top <- names(which.max(pr$prob))
    actual <- NULL
    if (nzchar(input$pick_animal %||% "")) {
      a <- animals[animals$Name == input$pick_animal, ][1, ]
      actual <- p(
        class = "muted mt-2",
        sprintf(
          "Actual IUCN status of %s: %s (%s).",
          a$Name,
          a$Status,
          a$Risk_Category
        ),
        if (a$Name %in% experiment()$test_names) {
          "It was in the held-out test set, so the forest has not seen it."
        } else if (a$Name %in% experiment()$train_names) {
          "Note: it was in the training set, so the forest has already seen it."
        } else {
          "It is excluded by the current data filters."
        }
      )
    }
    tagList(
      div(
        span(
          class = "pred-badge",
          style = paste0("background:", RISK_COLORS[[top]]),
          top
        ),
        span(
          class = "ms-2 muted",
          sprintf("%s probability", pct(max(pr$prob), 0))
        )
      ),
      actual
    )
  })

  output$pred_plot <- renderPlotly({
    pr <- prediction()
    df <- data.frame(
      Class = factor(names(pr$prob), levels = rev(RISK_LEVELS)),
      Prob = pr$prob
    )
    plot_ly(
      df,
      y = ~Class,
      x = ~Prob,
      color = ~Class,
      colors = RISK_COLORS,
      type = "bar",
      orientation = "h",
      text = ~ pct(Prob, 0),
      textposition = "outside",
      textfont = list(color = INK_2),
      cliponaxis = FALSE,
      hovertemplate = "%{y}: %{x:.1%}<extra></extra>"
    ) |>
      style_plot(
        showlegend = FALSE,
        bargap = 0.35,
        xaxis = axis(
          "Predicted probability (share of tree votes)",
          tickformat = ".0%",
          range = c(0, 1.1)
        ),
        yaxis = axis("")
      )
  })

  output$pred_details <- renderUI({
    pr <- prediction()
    f <- pr$features
    tagList(
      if (length(pr$imputed)) {
        p(
          class = "small muted",
          "Filled with training medians: ",
          paste(TRAIT_LABELS[pr$imputed], collapse = ", "),
          "."
        )
      },
      p(
        class = "small muted",
        sprintf(
          "Derived features: size category = %s, population band = %s. These are computed from weight and population size instead of being chosen by hand, as they were in my React form.",
          if ("Size_Category" %in% names(f)) {
            as.character(f$Size_Category)
          } else {
            as.character(size_category(f$Weight %||% NA))
          },
          if ("Population_Risk" %in% names(f)) {
            as.character(f$Population_Risk)
          } else {
            "n/a"
          }
        )
      ),
      p(
        class = "small muted",
        "This prediction uses the forest currently trained with the sidebar settings."
      )
    )
  })
}

shinyApp(ui, server)
