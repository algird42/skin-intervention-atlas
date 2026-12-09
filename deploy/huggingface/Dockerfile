# Hugging Face Space (Docker SDK) for the Skin Intervention Atlas Shiny app.
# The image clones the public GitHub repository at build time, so the Space needs only this Dockerfile and README.md.
# To pick up new commits: bump REPO_REV below (only the clone step is rebuilt), or Space settings -> "Factory rebuild".
FROM rocker/shiny:4.4.1

RUN apt-get update && apt-get install -y --no-install-recommends git && rm -rf /var/lib/apt/lists/*
RUN install2.r --error --skipinstalled shiny bslib dplyr tidyr ggplot2 DT scales

ARG REPO=https://github.com/algird42/skin-intervention-atlas
ARG REPO_REV=1
RUN git clone --depth 1 "$REPO" /home/shiny/atlas && chown -R 1000:1000 /home/shiny/atlas
WORKDIR /home/shiny/atlas

USER 1000
EXPOSE 7860
CMD ["R", "--quiet", "-e", "shiny::runApp('app', host = '0.0.0.0', port = 7860, launch.browser = FALSE)"]
