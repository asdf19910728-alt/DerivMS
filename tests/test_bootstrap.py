from sqlalchemy import select
from derivms.database.crud import initialize_database, backup_database
from derivms.database.models import SchemaVersion, Project
from derivms.config import Settings


def test_database_bootstrap_idempotent(tmp_path):
    path = tmp_path / "local.db"
    factory = initialize_database(path)
    with factory.begin() as session:
        session.add(Project(name="preserved", payload={"private": 1}))
    factory = initialize_database(path)
    with factory() as session:
        assert len(session.scalars(select(SchemaVersion)).all()) == 1
        assert session.scalar(select(Project)).payload == {"private": 1}
    backup = backup_database(path, tmp_path / "backups")
    with initialize_database(backup)() as session:
        assert session.scalar(select(Project)).name == "preserved"


def test_config_defaults():
    assert Settings().external_lookup_enabled is False
