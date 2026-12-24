# Fly Survival: tidy, rebuild the website, and check it before pushing.
# Open R in THIS folder (the one holding app_survival/) and run:  source("run_me.R")
# Nothing is committed or pushed.

stopifnot("Run this from the folder that contains app_survival/." = dir.exists("app_survival"))

## 1. the app folder must hold the app and nothing else --------------------------------------
# Everything in it is bundled into the page that every visitor downloads.
keep  <- c("app.R", "survival_CS_Prett.csv", "simulated_survival_3lines.csv")
extra <- setdiff(list.files("app_survival", all.files = TRUE, no.. = TRUE), keep)
if (length(extra)) {
  dir.create("tools", showWarnings = FALSE)
  for (f in extra) {
    from <- file.path("app_survival", f)
    if (grepl("\\.R$", f, ignore.case = TRUE)) {
      file.rename(from, file.path("tools", f)); cat("moved to tools/      :", f, "\n")
    } else {
      unlink(from, recursive = TRUE);           cat("removed from the app :", f, "\n")
    }
  }
} else cat("app_survival/ already holds only the app\n")
unlink(list.files(".", pattern = "^\\.DS_Store$", recursive = TRUE, all.files = TRUE))

## 2. packages --------------------------------------------------------------------------------
need <- c("shiny", "bslib", "survival", "coxme", "ggplot2", "patchwork", "jsonlite", "svglite", "shinylive")
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss))
  stop("Install these first:\n  install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")

## 3. optional: look at the app locally before rebuilding the site ------------------------------
# shiny::runApp("app_survival")             # uncomment, run, then press Esc to stop

## 4. rebuild the website from the app ---------------------------------------------------------
shinylive::export("app_survival", "docs")
file.create("docs/.nojekyll")

## 5. check that the new code actually reached the site -----------------------------------------
version <- sub('.*"(.*)".*', "\\1", grep("^APP_VERSION", readLines("app_survival/app.R"), value = TRUE)[1])
# app.json carries app.R as a JSON string, with its quotes escaped, so it is decoded before
# being searched. Looking for the version, rather than for wording that has been in the app
# for many releases, is what makes this catch an export that silently used an older app.R.
bundle <- jsonlite::fromJSON("docs/app.json", simplifyVector = FALSE)
inside <- paste(vapply(bundle, function(f) if (is.character(f$content)) f$content else "", ""),
                collapse = "\n")
ok     <- grepl(paste0('APP_VERSION <- "', version, '"'), inside, fixed = TRUE)
cat("\n--------------------------------------------------\n")
cat("app.R version      :", version, "\n")
cat("docs/app.json holds:", if (ok) "the new code" else "THE OLD CODE - the export did not take", "\n")
cat("bundled into the page:", paste(vapply(bundle, function(f) f$name, ""), collapse = ", "), "\n")
cat("--------------------------------------------------\n")
if (!ok) stop("Do not push: the site was not rebuilt from the current app.R")

# optional: view the built site exactly as GitHub will serve it, then press Esc
# httpuv::runStaticServer("docs")

cat("\nAll good. Then, in the terminal:\n",
    "  git add -A\n",
    "  git commit -m \"Fly Survival v", version, "\"\n",
    "  git push\n",
    "and reload the live page with Cmd+Shift+R.\n", sep = "")
