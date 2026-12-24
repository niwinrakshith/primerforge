# PrimerForge in a container: the same app, anywhere Docker runs.
#   docker build -t primerforge .
#   docker run -p 8501:8501 -v "$PWD/runs:/app/runs" -v "$PWD/cache:/app/cache" primerforge
FROM python:3.11-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends ncbi-blast+ mafft \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
EXPOSE 8501
ENV PRIMERFORGE_PASSWORD=""
CMD ["streamlit", "run", "app.py", "--server.port=8501", "--server.address=0.0.0.0", "--server.headless=true"]
