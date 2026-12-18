# Script to generate stock assessment report for 2027 petrale sole assessment

# Make sure tinytex is installed, and if not:

#install.packages("pak")
#pak::pkg_install("rstudio/tinytex")
#tinytex::install_tinytex(bundle = "TinyTeX-2")

# Download asar and stockplotr
install.packages("remotes")
remotes::install_github("nmfs-ost/asar")
remotes::install_github("nmfs-ost/stockplotr")

#quarto::quarto_version()

setwd()

install.packages("here")
here::here()

# If already have model results you can generate some plots and table to be inserted in the template
#output_file <- here::here("data","Report.sso")
#
#petrale_conout <- stockplotr::convert_output(
#  file = output_file,
#  model = "SS3", # optional, function recognizes model
#  save_dir = here::here("data","petrale_output.rda")
#)
#
## Read in converted output file
#load(here::here("data", "petrale_output.rda"))
## Run function
#stockplotr::save_all_plots(dat = out_new)

# I created an initial template using asar script below:
# Then, I edited the template to fit PFMC Terms of Reference (TOR)
# Copy the template files from the class repository and edit them.

asar::create_template(
  format = "pdf",
  office = "NWFSC",
  region = "U.S. West Coast",
  species = "Petrale sole",
  spp_latin = "Eopsetta jordani",
  year = 2027,
  author = c("Author"="NWFSC", "Author"="NWFSC", "Author"="NWFSC"),
  param_names = c("nf","sf"),
  param_values = c("North fleet", "South fleet"),
#  model_results = "../data/petrale_output.rda" # converted model output
)


