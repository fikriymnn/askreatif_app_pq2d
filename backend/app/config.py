from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_file=".env", extra="ignore")

    database_url: str = "postgresql+psycopg://askreatif:askreatif@localhost:5432/askreatif"
    cors_origins: list[str] = ["*"]
    seed_on_startup: bool = True
    # Production: one shared login for the whole site (web app and API).
    # Empty password = open, for local development only.
    site_user: str = "askreatif"
    site_password: str = ""
    # Folder with the Flutter web build; empty = serve the API only.
    web_dir: str = ""


settings = Settings()
