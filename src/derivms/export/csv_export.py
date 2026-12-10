import pandas as pd
from derivms.export.excel_export import safe_cell


def export_csv(records: list[dict]) -> bytes:
    return pd.DataFrame([{k: safe_cell(v) for k, v in r.items()} for r in records]).to_csv(index=False).encode("utf-8-sig")
