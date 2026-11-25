FROM condaforge/miniforge3:latest

WORKDIR /app

COPY default.yml /app/env/default.yml

RUN conda env create -f /app/env/default.yml && \
    conda clean -afy

ENV PATH=/opt/conda/env/default/bin:$PATH
