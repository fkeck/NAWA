
# Code and data for the paper NAWA eDNA x ML

This repository provides R code and data to reproduce results and figures from the paper:

Keck F., Brantschen J., Altermatt F.
A combination of machine-learning and eDNA reveals the genetic signature of environmental change at the landscape level


## Analyses

Scripts can be found in the `/R` directory. All the analyses can be ran from the master script `run_ML.R`.

## Dependencies

List of packages attached or called during the analyses: sf, raster, leaflet, dplyr, ggtern, ggvegan, tidyverse, bioseq, flexitarian, vegan, magrittr, tidymodels, patchwork, refdb, scales, biscale, ggspatial, cowplot, ranger.

The session info with version of each packages used for the analyses is available in `session-info.txt`.

## Additional required data
(Updated)
Derivat Gesamteinzugsgebiete:

The file can be downloaded from the following link:
https://data.geo.admin.ch/ch.bafu.wasser-einzugsgebietsgliederung/wasser-einzugsgebietsgliederung/wasser-einzugsgebietsgliederung_2056.gpkg.zip
after downloading, extract the file and copy EZG_Gewaesser.gpkg to geology directory. In case of link expiration, you can find the new link in the following website:
https://data.geo.admin.ch


previous (expired) link:
https://data.geo.admin.ch/ch.bafu.wasser-teileinzugsgebiete_2/gesamtseinzugsgebiete.zip 
