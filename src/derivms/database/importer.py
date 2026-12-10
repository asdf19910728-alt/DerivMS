from pathlib import Path
import hashlib
import json
import shutil
from datetime import date, datetime
import openpyxl
from sqlalchemy import select
from derivms.database.models import ImportBatch, SourceRow, Compound
from derivms.compounds.compound_service import structure_fields
from derivms.chemistry.structure_validator import inspect_structure

ALIASES = {
    "name": ["中文名称", "名称", "name", "Name"],
    "english_name": ["英文名称", "English Name"],
    "source_smiles": ["输入SMILES", "SMILES", "smiles"],
    "isomeric_smiles": ["Canonical isomeric SMILES", "Isomeric SMILES"],
    "formula": ["分子式（按结构式/盐型）", "分子式", "Formula"],
    "cas": ["CAS", "CAS Number"], "hmdb_id": ["HMDB ID", "HMDB"],
    "pubchem_cid": ["PubChem CID", "CID"],
}


def scalar(value):
    return value.isoformat() if isinstance(value, (date, datetime)) else value


def inspect_workbook(path: Path) -> dict:
    book = openpyxl.load_workbook(path, read_only=True, data_only=False)
    try:
        return {s.title: {"rows": s.max_row, "columns": s.max_column,
                          "headers": [scalar(v) for v in next(s.values, ())]} for s in book}
    finally:
        book.close()


def import_workbook(path: Path, factory, archive_directory: Path) -> dict:
    """Atomic/idempotent import; original binary retains images, formulas, formatting."""
    path = Path(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    with factory() as session:
        previous = session.scalar(select(ImportBatch).where(ImportBatch.sha256 == digest))
        if previous:
            return {**previous.metadata_json, "duplicate": True, "batch_id": previous.id}
    schema = inspect_workbook(path)
    archive_directory.mkdir(parents=True, exist_ok=True)
    archive = archive_directory / (digest + path.suffix.lower())
    if archive.exists():
        if hashlib.sha256(archive.read_bytes()).hexdigest() != digest:
            raise ValueError("原始归档校验失败；禁止覆盖。")
    else:
        shutil.copy2(path, archive)
    book = openpyxl.load_workbook(path, data_only=False)
    cached = openpyxl.load_workbook(path, data_only=True)
    stats = {"sha256": digest, "sheets": schema, "compounds": 0, "valid": 0,
             "invalid": 0, "missing": 0, "rows_preserved": 0, "flagged": 0,
             "formula_conflicts": 0, "smiles_conflicts": 0, "group_conflicts": 0,
             "unresolved_history": "AcAC / 3-HB 原始冲突需核对；未补造任何缺失记录。"}
    try:
        with factory.begin() as session:
            batch = ImportBatch(sha256=digest, filename=path.name, archive_path=str(archive), metadata_json={})
            session.add(batch)
            session.flush()
            for sheet in book:
                headers = [str(c.value or "").strip() for c in sheet[1]]
                mapping = {field: next((headers.index(a) for a in aliases if a in headers), None)
                           for field, aliases in ALIASES.items()}
                is_compound_sheet = mapping["name"] is not None and (
                    mapping["source_smiles"] is not None or mapping["isomeric_smiles"] is not None)
                for cells in sheet.iter_rows():
                    raw = [{"coordinate": c.coordinate, "value": scalar(c.value), "type": c.data_type,
                            "cached": scalar(cached[sheet.title][c.coordinate].value)} for c in cells]
                    source = SourceRow(batch_id=batch.id, sheet=sheet.title, row_number=cells[0].row, raw_cells=raw)
                    session.add(source)
                    stats["rows_preserved"] += 1
                    if not is_compound_sheet or cells[0].row == 1 or all(c.value is None for c in cells):
                        continue
                    session.flush()

                    def value(field):
                        index = mapping[field]
                        if index is None:
                            return ""
                        val = cached[sheet.title].cell(cells[0].row, index + 1).value
                        return "" if val is None else str(val).strip()

                    name, english = value("name"), value("english_name")
                    smiles = value("source_smiles") or value("isomeric_smiles")
                    fields, issues = {}, []
                    if smiles:
                        try:
                            fields = structure_fields(smiles)
                            issues.extend(fields.pop("issues"))
                            stats["valid"] += 1
                            if value("formula") and value("formula") != fields["formula"]:
                                issues.append("分子式冲突：原始 " + value("formula") + "；结构计算 " + fields["formula"])
                                stats["formula_conflicts"] += 1
                            alternate = value("isomeric_smiles")
                            if alternate:
                                try:
                                    if inspect_structure(alternate).isomeric_smiles != fields["isomeric_smiles"]:
                                        issues.append("两列 SMILES 结构/立体化学不一致；计算暂基于输入SMILES，需选择确认。")
                                        stats["smiles_conflicts"] += 1
                                except ValueError:
                                    issues.append("原始 Canonical isomeric SMILES 无效；保留待核查。")
                                    stats["smiles_conflicts"] += 1
                            differences = []
                            for group in fields["functional_groups"].values():
                                if group["name"] in headers:
                                    raw_count = cached[sheet.title].cell(cells[0].row, headers.index(group["name"]) + 1).value
                                    if isinstance(raw_count, (int, float)) and raw_count != group["count"]:
                                        differences.append(f'{group["name"]}: 原始{raw_count}/计算{group["count"]}')
                            if differences:
                                issues.append("官能团口径或结构差异（待审核）：" + "；".join(differences))
                                stats["group_conflicts"] += 1
                        except ValueError as exc:
                            fields = {"source_smiles": smiles, "structure_status": "invalid"}
                            issues.append(str(exc))
                            stats["invalid"] += 1
                    else:
                        fields = {"structure_status": "missing"}
                        issues.append("缺少 SMILES，保留原始记录；不从名称推造结构。")
                        stats["missing"] += 1
                    text = (name + " " + english).casefold()
                    if any(x in text for x in ("acac", "3-hb", "acetoacetic", "hydroxybutyr", "乙酰乙酸", "羟基丁酸")):
                        issues.append("AcAC / 3-HB 原始信息冲突：必须人工核实，禁止自动纠正。")
                    session.add(Compound(source_row_id=source.id, name=name or english or f"未命名行{cells[0].row}",
                                         english_name=english, cas=value("cas"), hmdb_id=value("hmdb_id"),
                                         pubchem_cid=value("pubchem_cid"), source=f"batch:{batch.id}/{sheet.title}/{cells[0].row}",
                                         issues=issues, review_status="pending", **fields))
                    stats["compounds"] += 1
                    stats["flagged"] += bool(issues)
            if not stats["compounds"]:
                raise ValueError("未找到同时包含名称与 SMILES 列的化合物表，请检查列名映射。")
            batch.metadata_json = stats
            batch_id = batch.id
    finally:
        book.close()
        cached.close()
    return {**stats, "duplicate": False, "batch_id": batch_id}
