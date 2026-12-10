import argparse
import json
from pathlib import Path
from derivms.config import ROOT, load_settings
from derivms.database.crud import initialize_database
from derivms.database.importer import import_workbook


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    result = import_workbook(args.path, initialize_database(load_settings().db_path), ROOT / "data/originals")
    output = ROOT / "reports/local/import_report.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "sheets"}, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
