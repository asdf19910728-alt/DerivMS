"""Recompute derived groups only; retain previous calculations in a local audit file."""
import json
from datetime import datetime
from sqlalchemy import select
from derivms.config import ROOT, load_settings
from derivms.database.crud import initialize_database, backup_database
from derivms.database.models import Compound, SourceRow
from derivms.compounds.compound_service import compound_dict
from derivms.functional_groups.detector import detect_groups


def refresh(factory, audit_path):
    with factory.begin() as session:
        records = session.scalars(select(Compound).where(Compound.structure_status == "valid", Compound.review_status == "pending")).all()
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        # Exclusive creation prevents accidental audit overwrite.
        with audit_path.open("x", encoding="utf-8") as handle:
            json.dump([compound_dict(r) for r in records], handle, ensure_ascii=False, indent=2)
        for record in records:
            groups = detect_groups(record.source_smiles)
            issues = [i for i in record.issues if not i.startswith("官能团口径或结构差异")]
            if record.source_row_id:
                row = session.get(SourceRow, record.source_row_id)
                header = session.scalar(select(SourceRow).where(SourceRow.batch_id == row.batch_id,
                                        SourceRow.sheet == row.sheet, SourceRow.row_number == 1))
                source = {h["value"]: c["cached"] for h, c in zip(header.raw_cells, row.raw_cells)}
                differences = [f'{g["name"]}: 原始{source[g["name"]]}/计算{g["count"]}' for g in groups.values()
                               if isinstance(source.get(g["name"]), (int, float)) and source[g["name"]] != g["count"]]
                if differences:
                    issues.append("官能团口径或结构差异（待审核）：" + "；".join(differences))
            record.functional_groups = groups
            record.issues = issues
        return len(records)


if __name__ == "__main__":
    path = load_settings().db_path
    print("Backup:", backup_database(path, ROOT / "backups"))
    audit = ROOT / "reports/local" / ("analysis-before-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f") + ".json")
    print("Updated:", refresh(initialize_database(path), audit))
    print("Previous calculations:", audit)
