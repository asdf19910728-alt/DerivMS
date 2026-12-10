from datetime import datetime
from zipfile import ZipFile, ZIP_DEFLATED
from derivms.config import ROOT, load_settings
from derivms.database.crud import backup_database


def main():
    directory = ROOT / "backups"
    db_copy = backup_database(load_settings().db_path, directory)
    target = directory / ("derivms-data-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f") + ".zip")
    with ZipFile(target, "w", ZIP_DEFLATED) as archive:
        archive.write(db_copy, "database/derivms.db")
        for folder in ("data", "rules", "config"):
            for path in (ROOT / folder).rglob("*"):
                if path.is_file():
                    archive.write(path, path.relative_to(ROOT).as_posix())
    print(f"Local backup: {target}")
    print("API keys in Windows Credential Manager/environment are not included.")


if __name__ == "__main__":
    main()

