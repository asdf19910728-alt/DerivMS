from pathlib import Path
import sqlite3
from datetime import datetime
from sqlalchemy import create_engine, event, select
from sqlalchemy.orm import sessionmaker
from derivms.database.models import Base, SchemaVersion

SCHEMA_VERSION = 1


def make_engine(path: Path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    engine = create_engine("sqlite:///" + path.as_posix(), connect_args={"timeout": 30})

    @event.listens_for(engine, "connect")
    def configure(connection, _):
        connection.execute("PRAGMA foreign_keys=ON")

    return engine


def backup_database(path: Path, directory: Path) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / ("derivms-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f") + ".db")
    with sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True) as src:
        with sqlite3.connect(target) as dst:
            src.backup(dst)
    return target


def initialize_database(path: Path):
    path = Path(path)
    if path.exists():
        with sqlite3.connect(path) as conn:
            exists = conn.execute("SELECT name FROM sqlite_master WHERE name='schema_versions'").fetchone()
            versions = [r[0] for r in conn.execute("SELECT version FROM schema_versions")] if exists else []
            if versions and max(versions) > SCHEMA_VERSION:
                raise RuntimeError("数据库版本高于程序版本；请升级程序。")
            if SCHEMA_VERSION not in versions:
                backup_database(path, path.parent / "migration_backups")
    engine = make_engine(path)
    Base.metadata.create_all(engine)
    factory = sessionmaker(engine, expire_on_commit=False)
    with factory.begin() as session:
        if not session.get(SchemaVersion, SCHEMA_VERSION):
            session.add(SchemaVersion(version=SCHEMA_VERSION))
    return factory

