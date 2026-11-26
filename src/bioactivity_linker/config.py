"""Runtime configuration read from the environment and an optional ``.env`` file."""

from pathlib import Path

from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    """Settings shared by all commands."""

    model_config = SettingsConfigDict(env_file=".env", env_file_encoding="utf-8", extra="ignore")

    #: Root directory for downloaded source releases and derived local databases.
    data_dir: Path = Path("data")


def get_settings() -> Settings:
    """Return settings from the environment (``DATA_DIR``) and ``.env``."""
    return Settings()
