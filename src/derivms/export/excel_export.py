from io import BytesIO
import json
import pandas as pd
from sqlalchemy import select
from derivms.database.models import Compound, SourceRow, ImportBatch
from derivms.compounds.compound_service import compound_dict


def safe_cell(value):
    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, str) and value.startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def export_compounds(session) -> bytes:
    buffer = BytesIO()
    records = [{k: safe_cell(v) for k, v in compound_dict(c).items()}
               for c in session.scalars(select(Compound).order_by(Compound.id))]
    # One cell per row avoids Excel's 32767-character truncation of large JSON rows.
    raw_cells = [{"batch_id": row.batch_id, "sheet": row.sheet, "row": row.row_number,
                  **{k: safe_cell(v) for k, v in cell.items()}}
                 for row in session.scalars(select(SourceRow)) for cell in row.raw_cells]
    with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
        pd.DataFrame(records).to_excel(writer, sheet_name="计算与审核", index=False)
        pd.DataFrame(raw_cells).to_excel(writer, sheet_name="原始单元格", index=False)
        pd.DataFrame([{"sha256": b.sha256, "filename": b.filename}
                      for b in session.scalars(select(ImportBatch))]).to_excel(writer, sheet_name="来源", index=False)
    return buffer.getvalue()
