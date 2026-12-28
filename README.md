# OmicsAnalystR 2

The R functions behind the [OmicsAnalyst](https://www.omicsanalyst.ca) 2.0 web server. With the package installed,
you can run the R commands of an analysis made on the website again on your own computer.

This package is for OmicsAnalyst 2.0. The R code of version 1.0 is at
[xia-lab/OmicsAnalystR](https://github.com/xia-lab/OmicsAnalystR). Both packages have the name `OmicsAnalystR`, so install
them in different library folders if you need both.

## Install

R 4.3 or later is needed.

```r
install.packages(c("BiocManager", "remotes"))
remotes::install_github("xia-lab/OmicsAnalystR-2.0", dependencies = TRUE,
                        repos = BiocManager::repositories(), upgrade = "never")
```

This also installs the CRAN and Bioconductor packages the code uses (more than 100, so the first time takes a while).
Some need system libraries first, for example Cairo, rgl, arrow and rhdf5. MOFA runs through the MOFA2 package,
which installs a Python environment of its own at the first run.

The knowledge network's connecting nodes use one more package, which is installed on its own:

```r
remotes::install_github("xia-lab/XiaLab_CppLib")
```

## Run an analysis again

1. In the Integration Explorer, open **History** and click **Save session**. You get `omicsanalyst_session.json.gz`.
   (Or download `Rhistory.R` from the **R history** tab. It holds the commands only, so there are no results to compare.)
2. Put it in a folder with your data and metadata files, as you uploaded them and with the same names.
3. In R, in that folder:

```r
library(OmicsAnalystR)
ReplayHistory("omicsanalyst_session.json.gz")
```

`ReplayHistory` runs the commands one at a time and says which fail. It then compares each result with the one saved in
the session and says whether the values are the same. A reference file that could not be downloaded is named at the end.

From a terminal: `Rscript tools/replay_history.R omicsanalyst_session.json.gz`

What you did in the browser (views opened, modules selected, the camera) is not R code. The session file records it too:
open the file on the website's Replay page to play it. That needs neither R nor an account.

## Reference data

Gene ID tables, pathway libraries, compound names and the interaction databases are downloaded from omicsanalyst.ca,
xialab.ca and data.xialab.ai the first time an analysis needs them, and kept in
`tools::R_user_dir("OmicsAnalystR", "data")`. The human network database, `kg_hsa.sqlite`, is a download of about 200 MB
and takes 780 MB on disk. To download them before working offline:

```r
DownloadOmicsData(org = "hsa")                                   # human
DownloadOmicsData(org = c("hsa", "mmu"), databases = "all")      # all networks of human and mouse
```

To keep them in another folder, set it before the first analysis:

```r
options(OmicsAnalystR.data.dir = "/path/to/folder")              # or the environment variable OMICSANALYSTR_DATA
```

## Licence

MIT

## For developers

The code is developed in the web application, which sources the files in `R/` and does not use the installed package.
After adding or removing a package in `R/`, run `Rscript tools/sync_description.R`. The checks are the `tools/test_*.R` files.
