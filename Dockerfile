# PlasmidPerm v2
#
# Build:  docker build -t plasmidperm:2 .
# CLI:    docker run --rm -v "$PWD":/data plasmidperm:2 -i /data/in.fasta -o /data/out
# GUI:    docker run --rm -p 8501:8501 --entrypoint plasmidperm-gui plasmidperm:2
FROM python:3.12-slim

LABEL org.opencontainers.image.title="PlasmidPerm" \
      org.opencontainers.image.description="Prediction of plasmid permissiveness from 16S rRNA sequences" \
      org.opencontainers.image.source="https://github.com/DaneshMoradigaravand/PlasmidPerm" \
      org.opencontainers.image.licenses="MIT"

WORKDIR /opt/plasmidperm
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY Metadata ./Metadata
COPY examples ./examples
COPY docs ./docs

RUN pip install --no-cache-dir ".[gui]" && \
    python -c "from plasmidperm.models import load_bundle; [load_bundle(p) for p in ('pB10','pKJK5','RP4')]"

ENV PLASMIDPERM_DATA=/opt/plasmidperm/Metadata \
    STREAMLIT_SERVER_ADDRESS=0.0.0.0 \
    STREAMLIT_SERVER_PORT=8501 \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false

EXPOSE 8501
WORKDIR /data
ENTRYPOINT ["plasmidperm"]
CMD ["--help"]
