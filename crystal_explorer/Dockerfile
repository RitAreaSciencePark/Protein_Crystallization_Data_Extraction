# Crystal Explorer container image.
#
#   docker build -t crystal-explorer:test .
#   docker run --rm -p 8000:8000 -e CE_SECRET_KEY=change-me -v ce-data:/data crystal-explorer:test
#
# Runtime data (SQLite database, pipeline outputs, PDB cache) is written to
# CE_DATA_DIR (/data), which must be a persistent volume.
FROM python:3.12-slim

# Image metadata (OCI standard labels), from pcde_metadata.yaml.
LABEL org.opencontainers.image.source="https://github.com/RitAreaSciencePark/Protein_Crystallization_Data_Extraction" 

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_ROOT_USER_ACTION=ignore \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    CE_DATA_DIR=/data

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt gunicorn==23.0.0

# Copy only what the app needs (source -> /app/...).
COPY manage.py .
COPY config/   config/
COPY pipeline/ pipeline/
COPY viewer/   viewer/

# Static files are collected at build time and served by WhiteNoise.
RUN CE_SECRET_KEY=build-only python manage.py collectstatic --noinput \
    && useradd --uid 1000 --create-home appuser \
    && mkdir -p /data \
    && chown -R appuser:appuser /data /app/pipeline

USER 1000
EXPOSE 8000

# One worker: searches run as background threads inside the web process, so
# a single process keeps them together; threads serve concurrent requests.
CMD ["sh", "-c", "python manage.py migrate --noinput && python manage.py mark_interrupted_runs && exec gunicorn config.wsgi:application --bind 0.0.0.0:8000 --workers 1 --threads 8 --timeout 300 --access-logfile -"]
