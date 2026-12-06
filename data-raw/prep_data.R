# -----------------------------------------------------------------------------
# prep_data.R
# Cleans the raw Kaggle "Animal Planet" file (animals_info.csv) into the small
# CSV the Shiny app reads (data/animals_clean.csv).
#
# This is the R port of update_dataset.py from my DS3010 project, plus the
# label-building steps that used to live in conservation.ipynb.
#
# Run from the repo root:   Rscript data-raw/prep_data.R
# Source data: https://www.kaggle.com/datasets/lainguyn123/animal-planet
# -----------------------------------------------------------------------------

raw_path <- "data-raw/animals_info.csv"
out_path <- "data/animals_clean.csv"

raw <- read.csv(
  raw_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  encoding = "UTF-8",
  na.strings = c("", "NA")
)

# helpers

# Pull every number out of a string. A range "16-60" averages to 38, which is
# the same "midpoint of the range" rule the Python version used.
midpoint <- function(v) {
  nums <- regmatches(v, gregexpr("[0-9]*\\.?[0-9]+", v))
  vapply(
    nums,
    function(n) {
      n <- as.numeric(n)
      if (length(n) == 0) NA_real_ else mean(n[seq_len(min(2, length(n)))])
    },
    numeric(1)
  )
}

# Generic "number + unit" parser.
#   units: named numeric vector, names are regexes checked in order,
#          values are the multiplier to the target unit.
#   reject: regex for values that are clearly in the wrong column
#   unitless_ok: accept bare numbers (multiplier 1)
parse_measure <- function(x, units, reject = NULL, unitless_ok = FALSE) {
  v <- tolower(trimws(x))
  v <- gsub(",", "", v)
  v <- gsub("\xe2\x80\x93|\xe2\x80\x94", "-", v, useBytes = TRUE) # en/em dashes -> hyphen
  out <- rep(NA_real_, length(v))
  ok <- !is.na(v) & v != "" & !grepl("unknown", v)
  if (!is.null(reject)) {
    ok <- ok & !grepl(reject, v)
  }
  mult <- rep(NA_real_, length(v))
  for (u in names(units)) {
    hit <- ok & is.na(mult) & grepl(u, v, perl = TRUE)
    mult[hit] <- units[[u]]
  }
  if (unitless_ok) {
    bare <- ok & is.na(mult) & !grepl("[a-z]", v)
    mult[bare] <- 1
  }
  use <- ok & !is.na(mult)
  out[use] <- midpoint(v[use]) * mult[use]
  out
}

# repair shifted taxonomy
# Some subspecies rows (e.g. "Bengal tiger") are shifted two columns to the
# right, so Class says "Chordata"/"Animalia" and the true class or order is
# sitting in a later column. My Python version treated these as "Other", even
# though most of them are mammals. Here I look for the real class further along
# the row, or infer it from the order.
real_classes <- c(
  "Mammalia",
  "Aves",
  "Reptilia",
  "Amphibia",
  "Gastropoda",
  "Bivalvia",
  "Cephalopoda",
  "Polyplacophora",
  "Scaphopoda"
)
ok_rows <- raw$Class %in% real_classes
order_to_class <- tapply(raw$Class[ok_rows], raw$Order[ok_rows], function(x) {
  names(which.max(table(x)))
})
order_to_class <- c(
  order_to_class,
  Haplorhini = "Mammalia",
  Strepsirrhini = "Mammalia",
  Caniformia = "Mammalia",
  Feliformia = "Mammalia",
  Neognathae = "Aves",
  Neoaves = "Aves"
)
shifted <- raw$Class %in% c("Chordata", "Animalia")
taxon_cols <- c("Order", "Suborder", "Family", "Genus", "Species")
raw$Class[shifted] <- apply(raw[shifted, taxon_cols], 1, function(v) {
  v <- v[!is.na(v)]
  hit <- v[v %in% real_classes]
  if (length(hit)) {
    return(hit[1])
  }
  hit <- unname(order_to_class[v[v %in% names(order_to_class)]])
  if (length(hit)) hit[1] else "Unknown"
})
# The other taxonomy columns in those rows are misaligned too, so blank them
raw[shifted, c("Order", "Family", "Species")] <- NA

# numeric traits (same target units as the Python version) 

length_units <- c(
  "[0-9 ]mm\\b" = 0.001,
  "[0-9 ]cm\\b|[0-9 ]c$" = 0.01,
  "[0-9 ]m\\b" = 1
) # -> metres
weight_units <- c(
  "[0-9 ]kg\\b" = 1,
  "\\b(t|tons?|tonnes?)\\b" = 1000,
  "[0-9 ]g\\b|grams?" = 0.001
) # -> kg
speed_units <- c("km/h|kmh|k/h|kph" = 1, "mph" = 1.60934, "m/s" = 3.6) # -> km/h
life_units <- c("yr|year|trs" = 1, "mo|month" = 1 / 12, "day" = 1 / 365) # -> years
pop_units <- c(
  "bn|billion" = 1e9,
  "mln|million|[0-9 ]m\\b" = 1e6,
  "thou|thousand" = 1e3
) # -> count
wrong_col <- "km/h|kg|yr|year"

clean <- data.frame(
  Name = raw$Name,
  Species = raw$Species,
  Class = raw$Class,
  Order = raw$Order,
  Family = raw$Family,
  Population_Size = parse_measure(
    raw$`Population size`,
    pop_units,
    unitless_ok = TRUE
  ),
  Life_Span = parse_measure(raw$`Life span`, life_units, unitless_ok = TRUE),
  Top_Speed = parse_measure(
    raw$`Top speed`,
    speed_units,
    reject = "mln|thou",
    unitless_ok = TRUE
  ),
  Weight = parse_measure(raw$Weight, weight_units, reject = "yr|cm"),
  Height = parse_measure(raw$Height, length_units, reject = wrong_col),
  Length = parse_measure(raw$Length, length_units, reject = wrong_col),
  Diet_Raw = raw$Diet,
  stringsAsFactors = FALSE
)

#  conservation status (the label) 
# The Population column is a Python dict stored as text, e.g.
# "{'Population trend': 'Stable', 'Population status': 'Least concern (LC)'}"
status_raw <- ifelse(
  grepl("'Population status': '", raw$Population, fixed = TRUE),
  sub(".*'Population status': '([^']*)'.*", "\\1", raw$Population),
  NA
)
status_code <- sub(".*\\(([A-Z]{2})\\).*", "\\1", status_raw)
status_code[!grepl("^[A-Z]{2}$", status_code)] <- NA

status_names <- c(
  LC = "Least Concern",
  NT = "Near Threatened",
  VU = "Vulnerable",
  EN = "Endangered",
  CR = "Critically Endangered",
  EW = "Extinct in the Wild",
  EX = "Extinct",
  DD = "Data Deficient",
  NE = "Not Evaluated"
)
clean$Status_Code <- status_code
clean$Status <- unname(status_names[status_code])

# NOTE: matching on the two-letter code fixes a bug in my original notebook.
# The raw data spells it "Critically endangered (CR)" (lower-case e), so the
# Python mapping missed all 986 CR animals and they ended up as "Unknown Risk".
clean$Risk_Category <- dplyr::case_when(
  status_code %in% c("CR", "EN") ~ "High Risk",
  status_code %in% c("VU", "NT") ~ "Medium Risk",
  status_code == "LC" ~ "Low Risk",
  TRUE ~ "Unknown Risk" # DD, NE, EX, EW
)

# Same rule as update_dataset.py: drop rows with no status at all
clean <- clean[!is.na(status_code), ]

#  categorical features (same rules as conservation.ipynb) 
clean$Class_Category <- ifelse(
  grepl("Mammalia", clean$Class),
  "Mammalia",
  "Other"
)

main_classes <- c("Aves", "Mammalia", "Reptilia", "Amphibia", "Gastropoda")
clean$Class_Group <- ifelse(clean$Class %in% main_classes, clean$Class, "Other")

clean$Diet_Type <- dplyr::case_when(
  is.na(clean$Diet_Raw) ~ "Unknown",
  grepl("Herbivore", clean$Diet_Raw) ~ "Herbivore",
  grepl("Carnivore", clean$Diet_Raw) ~ "Carnivore",
  TRUE ~ "Omnivore"
)
clean$Diet_Raw <- NULL

write.csv(clean, out_path, row.names = FALSE, fileEncoding = "UTF-8")
cat("Wrote", nrow(clean), "rows x", ncol(clean), "cols to", out_path, "\n")
print(table(clean$Risk_Category))
