# Copy the "Species knowledge base" Google Sheet into knowledge/ -------------
#
# Run before a model run whenever the sheet has changed:
#   Rscript scripts/snapshot_knowledge.R
# Then commit knowledge/ so the run can be traced to the exact rules used.
#
# Needs the googlesheets4 package. The first run opens a browser to sign in
# to Google (read-only access to Sheets); later runs reuse the cached token.

cfg <- yaml::read_yaml("config/config.yml")$default
id  <- cfg$knowledge$sheet_id
googlesheets4::gs4_auth(scopes = "https://www.googleapis.com/auth/spreadsheets.readonly")

today <- format(Sys.Date(), "%Y-%m-%d")
for (tab in c("species", "habitat_codes")) {
  x <- googlesheets4::read_sheet(id, sheet = tab, col_types = "c")
  out <- if (tab == "species") cfg$knowledge$traits_file else cfg$knowledge$habitat_codes_file
  data.table::fwrite(x, out)
  if (tab == "species") {
    data.table::fwrite(x, sub("\\.csv$", paste0("_", today, ".csv"), out))
  }
  message("Saved ", nrow(x), " rows from tab '", tab, "' to ", out)
}
