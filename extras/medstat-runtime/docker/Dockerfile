FROM rocker/r-ver:4.6.0

# System libraries needed by the suite's package set (survey/rms/netmeta/lcmm/graphics stack).
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
    libharfbuzz-dev libfribidi-dev libcairo2-dev \
    libgdal-dev libgeos-dev libproj-dev libudunits2-dev libsqlite3-dev \
    cmake libglpk-dev libgsl-dev git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY install_packages.R /tmp/install_packages.R
RUN Rscript /tmp/install_packages.R && rm /tmp/install_packages.R

COPY install_packages2.R /tmp/install_packages2.R
RUN Rscript /tmp/install_packages2.R && rm /tmp/install_packages2.R

# pandoc: required by gt's .docx export path (render_docx.R); its absence
# fails silently as a skipped table on Linux, caught by the container sweep.
# Kept as its own late layer so adding it never invalidates the package layers.
RUN apt-get update && apt-get install -y --no-install-recommends pandoc \
    && rm -rf /var/lib/apt/lists/*

# episensr (agreement module, outcome-misclassification QBA) depends on V8,
# whose p3m binary links libnode -- absent from rocker/r-ver (2026-08-23).
RUN apt-get update && apt-get install -y --no-install-recommends libnode-dev \
    && rm -rf /var/lib/apt/lists/* \
    && Rscript -e 'install.packages(c("episensr", "etm", "optmatch", "vcd")); stopifnot(requireNamespace("episensr"), requireNamespace("etm"))'

# Phase-5 R1 modules (2026-08-27): hierarchical-endpoints needs WINS/BuyseTest/
# maraca; self-controlled needs SCCS/gnm/dlnm. Late layer so earlier package
# layers stay cached.
RUN Rscript -e 'install.packages(c("WINS", "BuyseTest", "maraca", "SCCS", "gnm", "dlnm")); stopifnot(requireNamespace("WINS"), requireNamespace("BuyseTest"), requireNamespace("maraca"), requireNamespace("SCCS"), requireNamespace("gnm"), requireNamespace("dlnm"))'

# Phase-5 R2 upgrades (2026-08-28): multistate (mstate/msm/flexsurv), recurrent
# events (reda/frailtypack/reReg), flexible parametric survival (rstpm2/relsurv/
# flexsurvcure/date). Late layer, same caching rationale.
RUN Rscript -e 'install.packages(c("mstate", "msm", "flexsurv", "rstpm2", "relsurv", "reda", "frailtypack", "reReg", "flexsurvcure", "date")); ok <- sapply(c("mstate", "msm", "flexsurv", "rstpm2", "relsurv", "reda", "frailtypack", "reReg", "flexsurvcure", "date"), requireNamespace); stopifnot(all(ok))'

# markovMSM: the multistate upgrade's --test-markov live path (V-4).
RUN Rscript -e 'install.packages("markovMSM"); stopifnot(requireNamespace("markovMSM"))'

# Fable review-2 coverage work packages (2026-10-04): ordinal-regression (brant),
# interval-censored-survival (icenReg), dta-meta (mada), sample-size equivalence
# and repeated measures (TOSTER, longpower), baseline-table trend tests (clinfun),
# did-analysis (did), longitudinal GLMM negative binomial (glmmTMB). Late layer.
RUN Rscript -e 'pk <- c("brant", "icenReg", "mada", "TOSTER", "clinfun", "did", "glmmTMB", "longpower"); install.packages(pk); ok <- sapply(pk, requireNamespace); print(ok); stopifnot(all(ok))'

ENV LANG=C.UTF-8
ENV MEDSTAT_CONTAINER=1
CMD ["R", "--no-save"]
