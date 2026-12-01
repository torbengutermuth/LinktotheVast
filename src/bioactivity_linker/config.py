"""Runtime configuration read from the environment and an optional ``.env`` file."""

from pathlib import Path

from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    """Settings shared by all commands."""

    model_config = SettingsConfigDict(env_file=".env", env_file_encoding="utf-8", extra="ignore")

    #: Root directory for downloaded source releases and derived local databases.
    data_dir: Path = Path("data")

    #: SQLAlchemy URL of the main ``linker`` database (staging schemas, core, derived).
    database_url: str | None = None

    #: Server for the per-release ChEMBL databases (``chembl_<version>``). The database
    #: name in this URL is replaced by the release's name. Defaults to ``database_url``,
    #: so set it only when ChEMBL lives on a different server.
    chembl_database_url: str | None = None

    @property
    def chembl_server_url(self) -> str | None:
        return self.chembl_database_url or self.database_url


def get_settings() -> Settings:
    """Return settings from the environment (``DATA_DIR``, ``DATABASE_URL``, …) and ``.env``."""
    return Settings()
