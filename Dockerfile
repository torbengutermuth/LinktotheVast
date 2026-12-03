# The LinktotheVast CLI (`linktothevast`) in a container, next to the database from compose.yaml.
#
#   docker compose build app
#   docker compose run --rm app status
#   docker compose run --rm app load pdb
#   docker compose run --rm --entrypoint alembic app upgrade head
#
# Two stages: uv builds the virtual environment exactly as locked in uv.lock,
# and the runtime image gets that environment plus the PostgreSQL client tools
# (pg_restore for `load chembl`), without uv or build caches.
# Written for the classic builder as well as BuildKit (no RUN --mount).

ARG PYTHON_VERSION=3.11
ARG DEBIAN_RELEASE=trixie

FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE} AS build

COPY --from=ghcr.io/astral-sh/uv:0.13.7 /uv /usr/local/bin/uv

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never \
    UV_PROJECT_ENVIRONMENT=/app/.venv

WORKDIR /app

# Dependencies first: this layer is rebuilt only when the lock file changes.
COPY pyproject.toml uv.lock ./
RUN uv sync --locked --no-dev --no-install-project

COPY README.md alembic.ini ./
COPY src ./src
COPY migrations ./migrations
RUN uv sync --locked --no-dev --no-editable


FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE}

# pg_restore from PGDG, matching the server's major version (compose.yaml: postgres:18).
ARG POSTGRES_MAJOR=18
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl \
    && install -d /usr/share/postgresql-common/pgdg \
    && curl -fsSL -o /usr/share/postgresql-common/pgdg/apt.postgresql.org.asc \
        https://www.postgresql.org/media/keys/ACCC4CF8.asc \
    && . /etc/os-release \
    && echo "deb [signed-by=/usr/share/postgresql-common/pgdg/apt.postgresql.org.asc] https://apt.postgresql.org/pub/repos/apt ${VERSION_CODENAME}-pgdg main" \
        > /etc/apt/sources.list.d/pgdg.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends "postgresql-client-${POSTGRES_MAJOR}" \
    && apt-get purge -y curl \
    && apt-get autoremove -y \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY --from=build /app /app

# DATA_DIR is mounted here by compose.yaml. Runs as any UID (compose sets the
# host user's), so HOME points somewhere writable for libraries that cache there.
ENV PATH="/app/.venv/bin:${PATH}" \
    PYTHONUNBUFFERED=1 \
    DATA_DIR=/data \
    HOME=/tmp

ENTRYPOINT ["linktothevast"]
CMD ["--help"]
