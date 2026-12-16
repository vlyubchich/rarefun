# Update R files, then document the package to update the NAMESPACE and Rd files. Run this command from the package root directory.
# install.packages("devtools")
# install.packages("roxygen2")
devtools::document()

# Install so future workers load the current code
devtools::install()

# Reload the package and run tests
devtools::load_all()
devtools::test()

# Build the package tarball for CRAN submission
devtools::build(vignettes = TRUE)

# Add a GitHub Actions workflow for checking the package
usethis::use_github_action("check-standard")

# Check the package for CRAN submission with --as-cran option
devtools::check(cran = TRUE, args = "--as-cran")
