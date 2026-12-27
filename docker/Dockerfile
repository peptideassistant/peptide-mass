FROM python:3.13-alpine
ARG CREATED
LABEL org.opencontainers.image.title="Peptide mass" \
      org.opencontainers.image.created="$CREATED" \
      org.opencontainers.image.vendor="Peptide Assistant" \
      org.opencontainers.image.description="Formula, average mass, monoisotopic mass and m/z of a peptide from its one-letter sequence" \
      org.opencontainers.image.url="https://peptideassistant.com/go/peptidemass" \
      org.opencontainers.image.source="https://gitea.com/peptideassistant/peptide-mass" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="1.0.1" \
      io.artifacthub.package.readme-url="https://gitea.com/peptideassistant/peptide-mass/raw/branch/main/docker/README.md" \
      io.artifacthub.package.logo-url="https://peptideassistant.com/icons/icon-512.png" \
      io.artifacthub.package.license="MIT" \
      io.artifacthub.package.keywords="peptide,mass spectrometry,chemistry,proteomics"
RUN pip install --no-cache-dir --no-compile peptide-mass-calculator==1.0.1
USER nobody
ENTRYPOINT ["peptide-mass"]
