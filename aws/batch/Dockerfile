# Container for AWS Batch (also usable with Docker on any Linux host).
#   docker build -f aws/batch/Dockerfile -t sdfmrd:latest .      # from the repository root
FROM mambaorg/micromamba:1.5.8

COPY --chown=$MAMBA_USER:$MAMBA_USER env/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/sdf-ctdna-mrd
WORKDIR /opt/sdf-ctdna-mrd

# Batch mounts host scratch storage at /scratch; root avoids permission problems on it.
USER root
ENV LOCAL_ROOT=/scratch
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "bash", "/opt/sdf-ctdna-mrd/aws/batch/entrypoint.sh"]
