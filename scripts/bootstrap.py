from derivms.config import ROOT, load_settings
from derivms.database.crud import initialize_database
from derivms.utils.logging import configure_logging


def main():
    for folder in ("data/input", "data/examples", "data/exports", "data/originals", "backups", "reports/local"):
        (ROOT / folder).mkdir(parents=True, exist_ok=True)
    initialize_database(load_settings().db_path)
    configure_logging().info("Initialized schema version 1")
    print("DerivMS database initialized.")


if __name__ == "__main__":
    main()

