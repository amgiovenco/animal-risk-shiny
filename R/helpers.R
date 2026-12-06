# -----------------------------------------------------------------------------
# helpers.R — data prep, modeling and evaluation functions used by app.R.
# Shiny automatically sources every file in the R/ folder before app.R runs.
# -----------------------------------------------------------------------------

NUMERIC_TRAITS <- c(
  "Population_Size",
  "Life_Span",
  "Top_Speed",
  "Weight",
  "Height",
  "Length"
)

TRAIT_LABELS <- c(
  Population_Size = "Population size",
  Life_Span = "Life span (years)",
  Top_Speed = "Top speed (km/h)",
  Weight = "Weight (kg)",
  Height = "Height (m)",
  Length = "Length (m)"
)

CATEGORICAL_FEATURES <- c(
  "Class_Feature",
  "Diet_Type",
  "Size_Category",
  "Population_Risk"
)

FEATURE_LABELS <- c(
  TRAIT_LABELS,
  Class_Feature = "Taxonomic class",
  Diet_Type = "Diet type",
  Size_Category = "Size category",
  Population_Risk = "Population band",
  N_Measured = "# traits measured"
)

RISK_LEVELS <- c("High Risk", "Medium Risk", "Low Risk", "Unknown Risk")
RISK_COLORS <- c(
  "High Risk" = "#e34948",
  "Medium Risk" = "#eda100",
  "Low Risk" = "#2a78d6",
  "Unknown Risk" = "#8a8f98"
)

STATUS_LEVELS <- c(
  "Least Concern",
  "Near Threatened",
  "Vulnerable",
  "Endangered",
  "Critically Endangered",
  "Extinct in the Wild",
  "Extinct",
  "Data Deficient",
  "Not Evaluated"
)

size_category <- function(weight_kg) {
  cut(
    weight_kg,
    c(-Inf, 10, 100, 1000, Inf),
    right = FALSE,
    labels = c("Tiny", "Small", "Medium", "Large")
  )
}
population_band <- function(pop) {
  cut(
    pop,
    c(-Inf, 100, 1e4, 1e5, Inf),
    right = FALSE,
    labels = c("Critical", "Low", "Moderate", "Stable")
  )
}

load_animals <- function(path = "data/animals_clean.csv") {
  d <- read.csv(path, stringsAsFactors = FALSE, encoding = "UTF-8")
  d$Status <- factor(d$Status, levels = STATUS_LEVELS)
  d$Risk_Category <- factor(d$Risk_Category, levels = RISK_LEVELS)
  d$N_Measured <- rowSums(!is.na(d[NUMERIC_TRAITS]))
  d
}

# Build the modeling table from the user's settings.
#   include_unknown : keep the "Unknown Risk" class (DD / NE / extinct)?
#   min_measured    : only keep animals with at least this many measured traits
#   class_feature   : "binary" (Mammalia vs Other, as in my original) or "group"
#   add_n_measured  : add "# traits measured" as a feature (how well-studied it is)

filter_rows <- function(d, include_unknown = TRUE, min_measured = 0) {
  if (!include_unknown) {
    d <- d[d$Risk_Category != "Unknown Risk", ]
  }
  d <- d[d$N_Measured >= min_measured, ]
  d$Risk_Category <- droplevels(d$Risk_Category)
  d
}

stratified_split <- function(y, train_frac = 0.8, seed = 42) {
  set.seed(seed)
  idx <- unlist(lapply(split(seq_along(y), y), function(i) {
    i[sample.int(length(i), max(1, round(length(i) * train_frac)))]
  }))
  sort(unname(idx))
}

# Median imputation. Medians come from the TRAINING rows only, so no
# information from the test set leaks into the model
fit_imputer <- function(train) {
  vapply(
    NUMERIC_TRAITS,
    function(v) median(train[[v]], na.rm = TRUE),
    numeric(1)
  )
}

make_features <- function(
  d,
  medians,
  class_feature = "binary",
  add_n_measured = FALSE
) {
  x <- d[NUMERIC_TRAITS]
  for (v in NUMERIC_TRAITS) {
    x[[v]][is.na(x[[v]])] <- medians[[v]]
  }
  x$Class_Feature <- if (class_feature == "binary") {
    factor(d$Class_Category, levels = c("Mammalia", "Other"))
  } else {
    factor(
      d$Class_Group,
      levels = c(
        "Aves",
        "Mammalia",
        "Reptilia",
        "Amphibia",
        "Gastropoda",
        "Other"
      )
    )
  }
  x$Diet_Type <- factor(
    d$Diet_Type,
    levels = c("Carnivore", "Herbivore", "Omnivore", "Unknown")
  )
  x$Size_Category <- size_category(x$Weight)
  x$Population_Risk <- population_band(x$Population_Size)
  if (add_n_measured) {
    x$N_Measured <- d$N_Measured
  }
  x
}

# Inverse-frequency weights so every class counts equally during training
balanced_weights <- function(y) {
  w <- 1 / table(y)
  as.numeric(w[as.character(y)] / mean(w[as.character(y)]))
}

# Train + evaluate a random forest. Returns everything the UI needs.
run_experiment <- function(d, p) {
  d <- filter_rows(d, p$include_unknown, p$min_measured)
  if (nrow(d) < 50 || length(unique(d$Risk_Category)) < 2) {
    stop(
      "Too few animals left with these filters, so loosen the 'measured traits' filter."
    )
  }

  tr_idx <- stratified_split(d$Risk_Category, p$train_frac, p$seed)
  train <- d[tr_idx, ]
  test <- d[-tr_idx, ]
  meds <- fit_imputer(train)

  feats <- p$features
  if (length(feats) == 0) {
    stop("Select at least one feature.")
  }
  x_tr <- make_features(train, meds, p$class_feature, p$add_n_measured)
  x_te <- make_features(test, meds, p$class_feature, p$add_n_measured)
  if (p$add_n_measured) {
    feats <- c(feats, "N_Measured")
  }
  x_tr <- x_tr[feats]
  x_te <- x_te[feats]

  w <- if (p$balance == "balanced") {
    balanced_weights(train$Risk_Category)
  } else {
    NULL
  }
  mtry <- min(p$mtry, length(feats))

  rf <- ranger::ranger(
    x = x_tr,
    y = train$Risk_Category,
    num.trees = p$num_trees,
    mtry = mtry,
    max.depth = if (p$max_depth == 0) NULL else p$max_depth,
    min.node.size = p$min_node_size,
    case.weights = w,
    probability = TRUE,
    importance = "impurity",
    seed = p$seed,
    num.threads = 2
  )

  prob <- predict(rf, x_te)$predictions
  pred <- factor(
    colnames(prob)[max.col(prob, ties.method = "first")],
    levels = levels(train$Risk_Category)
  )

  list(
    model = rf,
    params = p,
    medians = meds,
    features = feats,
    n_train = nrow(train),
    n_test = nrow(test),
    truth = test$Risk_Category,
    pred = pred,
    prob = prob,
    test_names = test$Name,
    train_names = train$Name,
    metrics = classification_metrics(test$Risk_Category, pred),
    baseline = majority_baseline(train$Risk_Category, test$Risk_Category),
    importance = sort(rf$variable.importance, decreasing = TRUE),
    oob_error = rf$prediction.error # Brier score for probability forests
  )
}

majority_baseline <- function(y_train, y_test) {
  maj <- names(which.max(table(y_train)))
  list(class = maj, accuracy = mean(y_test == maj))
}

classification_metrics <- function(truth, pred) {
  lv <- levels(truth)
  cm <- table(Actual = factor(truth, lv), Predicted = factor(pred, lv))
  tp <- diag(cm)
  precision <- ifelse(colSums(cm) == 0, NA, tp / colSums(cm))
  recall <- ifelse(rowSums(cm) == 0, NA, tp / rowSums(cm))
  f1 <- ifelse(
    is.na(precision) | is.na(recall) | (precision + recall) == 0,
    0,
    2 * precision * recall / (precision + recall)
  )
  per_class <- data.frame(
    Class = lv,
    Support = as.integer(rowSums(cm)),
    Precision = precision,
    Recall = recall,
    F1 = f1,
    row.names = NULL
  )
  list(
    confusion = cm,
    per_class = per_class,
    accuracy = sum(tp) / sum(cm),
    balanced_accuracy = mean(recall, na.rm = TRUE),
    macro_f1 = mean(f1)
  )
}

# Model comparison: the same split + features fed to four other algorithms,
# like the comparison cell at the end of my Python notebook.
compare_models <- function(d, p) {
  res <- run_experiment(d, p)
  d2 <- filter_rows(d, p$include_unknown, p$min_measured)
  tr_idx <- stratified_split(d2$Risk_Category, p$train_frac, p$seed)
  train <- d2[tr_idx, ]
  test <- d2[-tr_idx, ]
  x_tr <- make_features(train, res$medians, p$class_feature, p$add_n_measured)[
    res$features
  ]
  x_te <- make_features(test, res$medians, p$class_feature, p$add_n_measured)[
    res$features
  ]
  y_tr <- train$Risk_Category
  y_te <- test$Risk_Category
  w <- if (p$balance == "balanced") {
    balanced_weights(y_tr)
  } else {
    rep(1, length(y_tr))
  }

  # Numeric design matrix (log-scaled + standardized) for the distance/linear models
  to_matrix <- function(x) {
    num <- intersect(names(x), c(NUMERIC_TRAITS, "N_Measured"))
    x[num] <- lapply(x[num], function(v) log10(pmax(v, 0) + 1))
    model.matrix(~ . - 1, data = x)
  }
  m_tr <- to_matrix(x_tr)
  m_te <- to_matrix(x_te)
  m_te <- m_te[, colnames(m_tr), drop = FALSE]
  ctr <- colMeans(m_tr)
  sds <- apply(m_tr, 2, sd)
  sds[sds == 0] <- 1
  s_tr <- scale(m_tr, ctr, sds)
  s_te <- scale(m_te, ctr, sds)

  out <- list()
  out[["Random forest"]] <- res$pred

  tree <- rpart::rpart(
    y ~ .,
    data = cbind(x_tr, y = y_tr),
    weights = w,
    method = "class",
    control = rpart::rpart.control(cp = 0.001, maxdepth = 10)
  )
  out[["Decision tree"]] <- predict(tree, x_te, type = "class")

  mn <- nnet::multinom(
    y ~ .,
    data = data.frame(s_tr, y = y_tr),
    weights = w,
    trace = FALSE,
    maxit = 300
  )
  out[["Logistic regression"]] <- predict(mn, data.frame(s_te))

  k_tr <- s_tr
  k_te <- s_te
  if (nrow(k_tr) > 8000) {
    # keep kNN responsive on the free server
    set.seed(p$seed)
    keep <- sample(nrow(k_tr), 8000)
    k_tr <- k_tr[keep, ]
    ky <- y_tr[keep]
  } else {
    ky <- y_tr
  }
  # Thousands of animals share identical imputed values, so a tiny jitter is
  # added to break distance ties (class::knn errors out on massive ties).
  set.seed(p$seed)
  k_tr <- k_tr + matrix(rnorm(length(k_tr), sd = 1e-4), nrow(k_tr))
  out[["k-nearest neighbors (k=15)"]] <- class::knn(k_tr, k_te, ky, k = 15)

  out[["Always guess majority class"]] <- factor(
    rep(res$baseline$class, length(y_te)),
    levels = levels(y_te)
  )

  do.call(
    rbind,
    lapply(names(out), function(nm) {
      m <- classification_metrics(
        y_te,
        factor(out[[nm]], levels = levels(y_te))
      )
      data.frame(
        Model = nm,
        Accuracy = m$accuracy,
        `Balanced accuracy` = m$balanced_accuracy,
        `Macro F1` = m$macro_f1,
        check.names = FALSE
      )
    })
  )
}

# Predict one animal with a trained experiment
predict_animal <- function(res, traits) {
  row <- data.frame(
    Population_Size = traits$Population_Size,
    Life_Span = traits$Life_Span,
    Top_Speed = traits$Top_Speed,
    Weight = traits$Weight,
    Height = traits$Height,
    Length = traits$Length,
    Class_Category = ifelse(
      traits$Class_Group == "Mammalia",
      "Mammalia",
      "Other"
    ),
    Class_Group = traits$Class_Group,
    Diet_Type = traits$Diet_Type,
    stringsAsFactors = FALSE
  )
  row$N_Measured <- sum(!is.na(unlist(row[NUMERIC_TRAITS])))
  x <- make_features(
    row,
    res$medians,
    res$params$class_feature,
    res$params$add_n_measured
  )
  prob <- predict(res$model, x[res$features])$predictions[1, ]
  list(prob = prob, features = x[res$features])
}

default_params <- function() {
  list(
    include_unknown = TRUE,
    min_measured = 0,
    class_feature = "binary",
    add_n_measured = FALSE,
    balance = "none",
    train_frac = 0.8,
    seed = 42,
    features = c(NUMERIC_TRAITS, CATEGORICAL_FEATURES),
    num_trees = 100,
    mtry = 3,
    max_depth = 15,
    min_node_size = 1
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a
