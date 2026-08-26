## base image with Debian + Python 3.12
FROM condaforge/miniforge3:latest

## set strict channel priorities for conda
RUN conda config --set channel_priority strict

## install snakemake
RUN mamba install -y -c conda-forge -c bioconda snakemake graphviz

# download + install Google Chrome (for kaleido/plotly to export plot .png/.svg)
RUN wget https://dl.google.com/linux/direct/google-chrome-stable_current_amd64.deb
RUN apt-get update && apt install -y ./google-chrome-stable_current_amd64.deb

## copy the pipeline code into the container
WORKDIR /app
COPY app /app

ENTRYPOINT ["python", "main.py"]