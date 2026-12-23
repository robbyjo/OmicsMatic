# Compare the unmodified DeepPheWAS 0.7.1 count/date operation on synthetic records.
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(lubridate))
source("phecode_generating.R")
people <- read.delim("people.tsv", colClasses = "character")
events <- read.delim("events.tsv", colClasses = "character")
mapping <- read.csv(gzfile("phecode_map_rollup_ICD10.gz"))
defs <- read.delim(gzfile("phecode_definitions.gz"))
joined <- events %>%
  filter(source %in% c("ICD10_1", "ICD10_2", "MD")) %>%
  left_join(mapping, by = c("code" = "ICD10"), relationship = "many-to-many") %>%
  transmute(eid, phecode = PHECODE, date = as.Date(date))
joined <- joined[complete.cases(joined), ]
defs <- defs[is.na(defs$sex_num) & defs$phecode %in% joined$phecode, ]
out <- vector("list", nrow(defs))
for (i in seq_len(nrow(defs))) {
  t <- defs[i, ]
  v <- phecoding(t$phecode_name, t$phecode, t$l1, t$u1, t$l2, t$u2, t$l3, t$u3,
                 NA, joined, character(), people)
  stopifnot(nrow(v) == nrow(people), !anyDuplicated(v$eid), setequal(v$eid, people$eid))
  out[[i]] <- data.frame(phecode = t$phecode, eid = v$eid,
                         package_count = v[[t$phecode_name]], earliest_date = v$earliest_date)
}
write.table(bind_rows(out), "expected.tsv", quote = FALSE, sep = "\t", row.names = FALSE)
print(sessionInfo())
