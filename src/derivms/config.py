from pathlib import Path
import os
import yaml
from pydantic import BaseModel, ConfigDict, Field

ROOT = Path(os.environ.get("DERIVMS_ROOT", Path(__file__).resolve().parents[2]))


class Settings(BaseModel):
    model_config = ConfigDict(extra="forbid")
    database_path: str = "database/derivms.db"
    log_directory: str = "logs"
    app_port: int = Field(default=8501, ge=1024, le=65535)
    external_lookup_enabled: bool = False

    @property
    def db_path(self) -> Path:
        return (ROOT / self.database_path).resolve()


def load_settings() -> Settings:
    values = {}
    for filename in ("settings.yaml", "settings.local.yaml"):
        path = ROOT / "config" / filename
        if path.exists():
            values.update(yaml.safe_load(path.read_text(encoding="utf-8")) or {})
    return Settings(**values)

