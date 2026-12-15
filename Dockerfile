FROM rocker/r-ver:4.3.2

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libcairo2-dev \
    libpango1.0-dev \
    libjpeg-dev \
    libpng-dev \
    libtiff5-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libgit2-dev \
    libxt-dev \
    libzip-dev \
    gfortran \
    libgsl-dev \
    libnode-dev \
    fonts-dejavu \
    xz-utils \
    fontconfig \
    wget \
    unzip \
  && rm -rf /var/lib/apt/lists/*

# Install Montserrat font (not available via apt in this base image)
RUN mkdir -p /usr/local/share/fonts/truetype/montserrat \
  && wget -O /usr/local/share/fonts/truetype/montserrat/Montserrat-VF.ttf "https://github.com/google/fonts/raw/main/ofl/montserrat/Montserrat%5Bwght%5D.ttf" \
  && fc-cache -f

# This image installs phiper 0.2.6 only, which covers the main pipeline
# (R/01-32). The review and DELTA validation scripts (R/33 onwards) were written
# against phiper 0.4.2 and will not run here; 0.4.2 removed exports that R/01-32
# depend on, so the two cannot share one library. See README.md
# ("Installation") for running those scripts.
COPY phiper_0.2.6.tar.gz /tmp/phiper_0.2.6.tar.gz

# The package list is what the main pipeline actually loads. tools/check_scripts.R
# checks it against the scripts, so a library() call added to R/01-32 without a
# matching entry here fails CI rather than the image.
RUN R -q -e "install.packages(c('arrow','Cairo','chk','data.table','DBI','dbplyr','digest','dplyr','duckdb','emmeans','forcats','future','future.apply','ggalluvial','ggbreak','ggnewscale','ggplot2','ggpubr','ggrepel','ggsignif','htmlwidgets','knitr','lme4','locfdr','magrittr','openxlsx','pak','patchwork','plotly','png','purrr','furrr','randomcoloR','RColorBrewer','rlang','readr','readxl','remotes','reshape2','rstatix','Rtsne','RcppParallel','scales','scico','showtext','stringr','svglite','sysfonts','tibble','tidyr','tidyselect','vegan','viridisLite','withr','writexl'), repos='https://cloud.r-project.org')" \
  && R -q -e "install.packages('/tmp/phiper_0.2.6.tar.gz', repos=NULL, type='source')" \
  && R -q -e "remotes::install_github('Polymerase3/phiperio', ref = 'cd3f886b5dfed8be36e32ed628cb48c40a7993d0')"

WORKDIR /work
ENTRYPOINT ["Rscript"]
CMD ["R/03-analysis.R"]
