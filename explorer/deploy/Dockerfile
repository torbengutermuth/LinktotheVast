# The explorer for a public server (deploy/compose.yaml). Build context: the explorer folder.
#
#   docker compose -f deploy/compose.yaml build explorer
#
# Two stages like the CLI image: uv builds the environment exactly as locked, the runtime image
# gets the environment and the app, without uv. Classic builder friendly (no RUN --mount).

ARG PYTHON_VERSION=3.11
ARG DEBIAN_RELEASE=trixie

FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE} AS build
COPY --from=ghcr.io/astral-sh/uv:0.13.7 /uv /usr/local/bin/uv
ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never \
    UV_PROJECT_ENVIRONMENT=/app/.venv
WORKDIR /app
COPY pyproject.toml uv.lock ./
RUN uv sync --locked --no-dev --no-install-project
# The 3D viewer (pdbe-molstar), pinned and checked against its SHA-512; served from
# /app/static/molstar/ so visitors' browsers load no code from a CDN.
COPY deploy/fetch_molstar.py ./deploy/fetch_molstar.py
RUN python deploy/fetch_molstar.py /app/static/molstar


FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE}

# RDKit's drawing module links against the X render libraries even for SVG.
RUN apt-get update \
    && apt-get install -y --no-install-recommends libxrender1 libxext6 \
    && rm -rf /var/lib/apt/lists/* \
    && install -d -o 1000 -g 1000 /state

WORKDIR /app
COPY --from=build /app/.venv /app/.venv
COPY app.py common.py auth.py analytics.py differences.py residues.py molstar.py uniprot.py suggest.py search_box.js search_box.css ./
COPY --from=build /app/static ./static
COPY views ./views
COPY deploy/manage_users.py ./deploy/manage_users.py

# /state holds users.json; a named volume mounted there starts with this owner.
ENV PATH="/app/.venv/bin:${PATH}" \
    PYTHONUNBUFFERED=1 \
    HOME=/tmp \
    EXPLORER_MODE=public \
    EXPLORER_USERS_FILE=/state/users.json
USER 1000:1000
EXPOSE 8501

HEALTHCHECK --interval=30s --timeout=5s --start-period=30s \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8501/_stcore/health')"

# No tracebacks for visitors (they can name tables and queries), no file watching, no
# developer menu.
CMD ["streamlit", "run", "app.py", \
     "--server.address=0.0.0.0", "--server.port=8501", "--server.headless=true", \
     "--server.fileWatcherType=none", "--browser.gatherUsageStats=false", \
     "--client.toolbarMode=viewer", "--client.showErrorDetails=none", \
     "--server.enableStaticServing=true"]
