from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_file=".env", extra="ignore")

    database_url: str = "postgresql+psycopg://askreatif:askreatif@localhost:5432/askreatif"
    cors_origins: list[str] = ["*"]
    seed_on_startup: bool = True


settings = Settings()
