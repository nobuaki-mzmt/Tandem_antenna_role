# README
## Article Information
This repository provides access to the data and source code used for this manuscript.
### **Maintaining tandem movement cohesion through antennal movements in termites**
#### Nobuaki Mizumoto, Samuel Reiter
Contact, Nobuaki Mizumoto: nzm0095@auburn.edu

This paper is published in [Journal of the Royal Society Interface](https://doi.org/10.1098/rsif.2025.0487).  
Preprint is available at [bioRxiv](https://doi.org/10.1101/2025.02.13.638054).  
Data is also archived at [Dryad](https://doi.org/10.5061/dryad.1ns1rn94q).

This study investigates the termite tandem run, focusing on how termites use antennae and regulate movement patterns according to physical contact with the partner. We recorded movement patterns of single termites and mating pairs in two different species, _Reticulitermes speratus_ and _Coptotermes formosanus_. We also observe the tandem running behavior of _R. speratus_ when we cut their antennae. We used the posture tracking software, [SLEAP](https://sleap.ai), to extract trajectories of each body part. All these raw data were stored in the data_raw folder.

Run the codes sequentially as described below. 

## Table of Contents
This repository includes tracking data and Python/R codes for analysis. Note that data were removed from the GitHub repository due to the file size (available at Dryad).
- analysis
	- code - run in this order
		- [data_prep.py](analysis/code/data_prep.py) - 1. Preprocess SLEAP tracking data (inc., fill missing data by linear interpolation, applying median filter with kernel size 5 using scipy.signal.medfilt function, fill NAN for removed antenna vector, scaling in mm from pixel). Then extract the data of interest for further analysis
		- [data_fmt_forR.py](analysis/code/data_fmt_forR.py) - 2. create fmt data (in FEATHER format) to visualize results and perform statistics in R.
		- [data_preprep.R](analysis/code/data_preprep.R) - 3. additional preprocessing using R
		- [output_heatmap.R](analysis/script/output_heatmap.R) - 4-1. create a heatmap plot for antenna positions
		- [output_antenna_move.R](analysis/script/output_antenna_move.R) - 4-2. analysis on antenna movements
		- [output_distance.R](analysis/script/output_distance.R) - 4-3. analysis on the distance between leader and follower
		- [sleap_model_evaluation.py](analysis/code/sleap_model_evaluation.py) - 0. additional script to obtain mAP and mAR.
	- data_raw - raw data in h5 format
		- control: observation without antenna removal, antenna: antena removal experiments (00: no antenna, 10: full-cut, 15: half cut, 20: control)
		- file name format
			- control: Species_dishsize_pairing_colony_rep.h5
				- pairing: F (female), M (male), FM (female-male pair)
			- antenna: Species_dishsize_treatment_colony_rep.h5
	- data_fmt - add temporal data generated from raw data. see codes for how they were generated.
	- output - generated figures are stored here
	- palp_measurement - they were measured using [this code](https://github.com/nobuaki-mzmt/cop_homo_tandem_cf-vs-cg/blob/main/analysis/code/video_scale_BL.py). 

Definition of variables in res.csv in [palp_measurement](analysis/palp_measurement).
- name: name of the observed pair, corresponding to video names
- width: the width of the video frame - 2000 px
- height: the height of the video frame - 2000 px
- length: the length of the video in frames
- fps: Frames per second (fps)
- frame: the specific frame number used for palp length measurement. unitless (integer).
- scale: the size of the scaling object. (ignore this col as we used 2000 px = dish size)
- bodyLength0: the length of the left palp in pixels (px)
- bodyLength1: the length of the right palp in pixels (px)


## Session information
### Python (data processing)
```
Python version 3.9.13
h5py: 3.7.0
pandas: 1.5.2
numpy: 1.23.2
opencv-python: 4.6.0.66
scipy: 1.9.3
```

### R
```
> library(devtools)
> session_info()
─ Session info ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
 setting  value
 version  R version 4.3.1 (2023-06-16 ucrt)
 os       Windows 11 x64 (build 22631)
 system   x86_64, mingw32
 ui       RStudio
 language en
 collate  English_United States.utf8
 ctype    English_United States.utf8
 tz       America/Chicago
 date     2025-01-21
 rstudio  2024.12.0+467 Kousa Dogwood (desktop)
 pandoc   3.2 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)

─ Packages ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
 package     * version  date (UTC) lib source
 abind         1.4-5    2016-07-21 [1] CRAN (R 4.3.0)
 arrow       * 14.0.0.2 2023-12-02 [1] CRAN (R 4.3.2)
 assertthat    0.2.1    2019-03-21 [1] CRAN (R 4.3.2)
 backports     1.4.1    2021-12-13 [1] CRAN (R 4.3.0)
 base64enc     0.1-3    2015-07-28 [1] CRAN (R 4.3.1)
 bdsmatrix   * 1.3-6    2022-06-03 [1] CRAN (R 4.3.1)
 bit           4.0.5    2022-11-15 [1] CRAN (R 4.3.2)
 bit64         4.0.5    2020-08-30 [1] CRAN (R 4.3.2)
 boot          1.3-28.1 2022-11-22 [2] CRAN (R 4.3.1)
 broom         1.0.5    2023-06-09 [1] CRAN (R 4.3.1)
 cachem        1.0.8    2023-05-01 [1] CRAN (R 4.3.2)
 callr         3.7.3    2023-06-20 [1] CRAN (R 4.3.2)
 car         * 3.1-2    2023-03-30 [1] CRAN (R 4.3.1)
 carData     * 3.0-5    2022-01-11 [1] CRAN (R 4.3.1)
 checkmate     2.3.1    2023-12-04 [1] CRAN (R 4.3.2)
 cli           3.6.1    2023-03-23 [1] CRAN (R 4.3.1)
 cluster       2.1.4    2022-08-22 [2] CRAN (R 4.3.1)
 codetools     0.2-19   2023-02-01 [2] CRAN (R 4.3.1)
 colorspace    2.1-0    2023-01-23 [1] CRAN (R 4.3.1)
 coxme       * 2.2-18.1 2022-10-03 [1] CRAN (R 4.3.2)
 crayon        1.5.2    2022-09-29 [1] CRAN (R 4.3.1)
 data.table  * 1.14.8   2023-02-17 [1] CRAN (R 4.3.1)
 devtools    * 2.4.5    2022-10-11 [1] CRAN (R 4.3.3)
 digest        0.6.33   2023-07-07 [1] CRAN (R 4.3.1)
 dplyr       * 1.1.2    2023-04-20 [1] CRAN (R 4.3.1)
 ellipsis      0.3.2    2021-04-29 [1] CRAN (R 4.3.1)
 evaluate      0.21     2023-05-05 [1] CRAN (R 4.3.1)
 fansi         1.0.4    2023-01-22 [1] CRAN (R 4.3.1)
 farver        2.1.1    2022-07-06 [1] CRAN (R 4.3.1)
 fastmap       1.1.1    2023-02-24 [1] CRAN (R 4.3.2)
 foreign       0.8-84   2022-12-06 [2] CRAN (R 4.3.1)
 Formula       1.2-5    2023-02-24 [1] CRAN (R 4.3.1)
 fs            1.6.3    2023-07-20 [1] CRAN (R 4.3.1)
 generics      0.1.3    2022-07-05 [1] CRAN (R 4.3.1)
 ggplot2     * 3.4.2    2023-04-03 [1] CRAN (R 4.3.1)
 ggpubr      * 0.6.0    2023-02-10 [1] CRAN (R 4.3.2)
 ggsignif      0.6.4    2022-09-09 [1] CRAN (R 4.3.2)
 glue          1.6.2    2022-02-24 [1] CRAN (R 4.3.1)
 gridExtra     2.3      2017-09-09 [1] CRAN (R 4.3.1)
 gtable        0.3.3    2023-03-21 [1] CRAN (R 4.3.1)
 Hmisc         5.1-1    2023-09-12 [1] CRAN (R 4.3.2)
 htmlTable     2.4.2    2023-10-29 [1] CRAN (R 4.3.2)
 htmltools     0.5.7    2023-11-03 [1] CRAN (R 4.3.2)
 htmlwidgets   1.6.2    2023-03-17 [1] CRAN (R 4.3.2)
 httpuv        1.6.12   2023-10-23 [1] CRAN (R 4.3.2)
 isoband       0.2.7    2022-12-20 [1] CRAN (R 4.3.1)
 km.ci         0.5-6    2022-04-06 [1] CRAN (R 4.3.2)
 KMsurv        0.1-5    2012-12-03 [1] CRAN (R 4.3.1)
 knitr         1.45     2023-10-30 [1] CRAN (R 4.3.2)
 labeling      0.4.2    2020-10-20 [1] CRAN (R 4.3.0)
 later         1.3.1    2023-05-02 [1] CRAN (R 4.3.2)
 lattice       0.21-8   2023-04-05 [2] CRAN (R 4.3.1)
 lifecycle     1.0.4    2023-11-07 [1] CRAN (R 4.3.3)
 lme4        * 1.1-34   2023-07-04 [1] CRAN (R 4.3.1)
 magrittr      2.0.3    2022-03-30 [1] CRAN (R 4.3.1)
 MASS        * 7.3-60   2023-05-04 [2] CRAN (R 4.3.1)
 Matrix      * 1.6-1    2023-08-14 [1] CRAN (R 4.3.1)
 memoise       2.0.1    2021-11-26 [1] CRAN (R 4.3.2)
 mgcv          1.8-42   2023-03-02 [2] CRAN (R 4.3.1)
 mime          0.12     2021-09-28 [1] CRAN (R 4.3.1)
 miniUI        0.1.1.1  2018-05-18 [1] CRAN (R 4.3.2)
 minqa         1.2.6    2023-09-11 [1] CRAN (R 4.3.1)
 multcomp    * 1.4-25   2023-06-20 [1] CRAN (R 4.3.1)
 MuMIn       * 1.48.4    2024-06-22 [1] CRAN (R 4.3.3)
 munsell       0.5.0    2018-06-12 [1] CRAN (R 4.3.1)
 mvtnorm     * 1.2-3    2023-08-25 [1] CRAN (R 4.3.1)
 nlme          3.1-162  2023-01-31 [2] CRAN (R 4.3.1)
 nloptr        2.0.3    2022-05-26 [1] CRAN (R 4.3.1)
 nnet          7.3-19   2023-05-03 [2] CRAN (R 4.3.1)
 patchwork   * 1.2.0    2024-01-08 [1] CRAN (R 4.3.2)
 pillar        1.9.0    2023-03-22 [1] CRAN (R 4.3.1)
 pkgbuild      1.4.2    2023-06-26 [1] CRAN (R 4.3.2)
 pkgconfig     2.0.3    2019-09-22 [1] CRAN (R 4.3.1)
 pkgload       1.3.2.1  2023-08-09 [1] CRAN (R 4.3.1)
 prettyunits   1.1.1    2020-01-24 [1] CRAN (R 4.3.1)
 processx      3.8.2    2023-06-30 [1] CRAN (R 4.3.1)
 profvis       0.3.8    2023-05-02 [1] CRAN (R 4.3.2)
 promises      1.2.1    2023-08-10 [1] CRAN (R 4.3.2)
 ps            1.7.5    2023-04-18 [1] CRAN (R 4.3.1)
 purrr         1.0.2    2023-08-10 [1] CRAN (R 4.3.1)
 R6            2.5.1    2021-08-19 [1] CRAN (R 4.3.1)
 ragg          1.2.6    2023-10-10 [1] CRAN (R 4.3.2)
 Rcpp          1.0.10   2023-01-22 [1] CRAN (R 4.3.1)
 remotes       2.4.2.1  2023-07-18 [1] CRAN (R 4.3.2)
 rlang         1.1.1    2023-04-28 [1] CRAN (R 4.3.1)
 rmarkdown     2.25     2023-09-18 [1] CRAN (R 4.3.2)
 rpart         4.1.19   2022-10-21 [2] CRAN (R 4.3.1)
 rstatix     * 0.7.2    2023-02-01 [1] CRAN (R 4.3.2)
 rstudioapi    0.15.0   2023-07-07 [1] CRAN (R 4.3.2)
 sandwich      3.0-2    2022-06-15 [1] CRAN (R 4.3.1)
 scales        1.2.1    2022-08-20 [1] CRAN (R 4.3.1)
 sessioninfo   1.2.2    2021-12-06 [1] CRAN (R 4.3.2)
 shiny         1.7.5.1  2023-10-14 [1] CRAN (R 4.3.2)
 stringi       1.7.12   2023-01-11 [1] CRAN (R 4.3.0)
 stringr     * 1.5.1    2023-11-14 [1] CRAN (R 4.3.3)
 survival    * 3.5-5    2023-03-12 [2] CRAN (R 4.3.1)
 survminer   * 0.4.9    2021-03-09 [1] CRAN (R 4.3.2)
 survMisc      0.5.6    2022-04-07 [1] CRAN (R 4.3.2)
 systemfonts   1.0.5    2023-10-09 [1] CRAN (R 4.3.2)
 textshaping   0.3.7    2023-10-09 [1] CRAN (R 4.3.2)
 TH.data     * 1.1-2    2023-04-17 [1] CRAN (R 4.3.1)
 tibble        3.2.1    2023-03-20 [1] CRAN (R 4.3.1)
 tidyr         1.3.0    2023-01-24 [1] CRAN (R 4.3.1)
 tidyselect    1.2.1    2024-03-11 [1] CRAN (R 4.3.3)
 tzdb          0.4.0    2023-05-12 [1] CRAN (R 4.3.3)
 urlchecker    1.0.1    2021-11-30 [1] CRAN (R 4.3.2)
 usethis     * 2.2.2    2023-07-06 [1] CRAN (R 4.3.2)
 utf8          1.2.3    2023-01-31 [1] CRAN (R 4.3.1)
 vctrs         0.6.3    2023-06-14 [1] CRAN (R 4.3.1)
 viridis     * 0.6.3    2023-05-03 [1] CRAN (R 4.3.1)
 viridisLite * 0.4.2    2023-05-02 [1] CRAN (R 4.3.1)
 withr         3.0.0    2024-01-16 [1] CRAN (R 4.3.3)
 xfun          0.41     2023-11-01 [1] CRAN (R 4.3.2)
 xtable        1.8-4    2019-04-21 [1] CRAN (R 4.3.2)
 zoo           1.8-12   2023-04-13 [1] CRAN (R 4.3.2)
```
