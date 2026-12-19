FROM satijalab/seurat:5.5.0

ENV DEBIAN_FRONTEND=noninteractive

# System deps
RUN apt-get update && apt-get install -y \
    curl git gh build-essential sudo \
    && rm -rf /var/lib/apt/lists/*

# Node (for mystmd)
RUN curl -fsSL https://deb.nodesource.com/setup_20.x | bash - \
    && apt-get install -y nodejs

RUN npm install -g mystmd@1.8.2

# rstudio user
ARG USERNAME=rstudio
RUN echo "$USERNAME ALL=(ALL) NOPASSWD:ALL" >> /etc/sudoers

# Install debug tools and dependencies
RUN apt-get update && apt-get install -y gdb cmake zlib1g-dev less

# Install bashdb for version 5.2
RUN apt-get update && apt-get install -y build-essential texinfo wget \
    && wget https://github.com/Trepan-Debuggers/bashdb/releases/download/5.2-1.2.0/bashdb-5.2-1.2.0.tar.gz \
    && tar -xzf bashdb-5.2-1.2.0.tar.gz \
    && cd bashdb-5.2-1.2.0 && ./configure && make && make install \
    && cd .. && rm -rf bashdb-5.2-1.2.0*


RUN apt-get update && apt-get install -y openssh-client

# Install Azimuth
RUN apt-get update && sudo apt-get install -y libgsl-dev
RUN Rscript -e 'options(timeout = 2400); \
    options(BioC_mirror = "https://packagemanager.posit.co/bioconductor"); \
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); \
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes"); \
    BiocManager::install("BSgenome.Hsapiens.UCSC.hg38", update = FALSE, ask = FALSE); \
    remotes::install_github("satijalab/azimuth", ref = "master", upgrade = "never")'

RUN apt-get update && sudo apt-get install -y rsync default-jdk

USER $USERNAME
WORKDIR /workspace

RUN Rscript -e "install.packages('languageserver', repos='https://cloud.r-project.org')"
ENV R_HOME "/usr/local/bin/R"

# Install for R complier
RUN sudo apt-get install -y libreadline-dev libxt-dev
RUN sudo apt-get update && sudo apt-get install -y python3-pip

ENTRYPOINT ["bash", "-l"]