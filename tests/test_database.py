from io import BytesIO
import hashlib
import openpyxl
import pytest
from sqlalchemy import select, func
from derivms.database.crud import initialize_database
from derivms.database.models import Compound, SourceRow, ImportBatch
from derivms.database.importer import import_workbook
from derivms.compounds.compound_service import add_compound, search_compounds
from derivms.export.excel_export import export_compounds


def workbook(path):
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.append(["中文名称", "英文名称", "输入SMILES", "分子式", "自定义原始字段"])
    sheet.append(["乳酸", "Lactic acid", "CC(O)C(=O)O", "C3H6O3", "原始备注"])
    sheet.append(["同名", "isomer1", "C[C@H](O)C(=O)O", "C3H6O3", "保留"])
    sheet.append(["同名", "isomer2", "C[C@@H](O)C(=O)O", "C3H6O3", "保留"])
    sheet.append(["AcAC", "3-HB conflicting", "bad", "C4H6O3", "=1+1"])
    sheet.append(["未知", "Unknown", None, None, "不补造"])
    book.save(path)


def test_lossless_idempotent_import_export(tmp_path):
    path = tmp_path / "original.xlsx"
    workbook(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    factory = initialize_database(tmp_path / "db.sqlite")
    result = import_workbook(path, factory, tmp_path / "archive")
    assert (result["compounds"], result["valid"], result["invalid"], result["missing"]) == (5, 3, 1, 1)
    assert import_workbook(path, factory, tmp_path / "archive")["duplicate"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    assert (tmp_path / "archive" / (digest + ".xlsx")).read_bytes() == path.read_bytes()
    with factory() as session:
        assert session.scalar(select(func.count()).select_from(Compound)) == 5
        assert len(search_compounds(session, "同名")) == 2
        assert len(search_compounds(session, "LACTIC")) == 1
        assert not search_compounds(session, "' OR 1=1 --")
        conflict = search_compounds(session, "AcAC")[0]
        assert any("冲突" in s for s in conflict.issues)
        raw = session.get(SourceRow, conflict.source_row_id)
        assert raw.raw_cells[-1]["value"] == "=1+1"
        exported = openpyxl.load_workbook(BytesIO(export_compounds(session)))
        assert exported["计算与审核"].max_row == 6
        assert exported["原始单元格"].max_row == 31


def test_manual_confirmation_and_persistence(tmp_path):
    path = tmp_path / "db.sqlite"
    factory = initialize_database(path)
    with factory.begin() as session:
        with pytest.raises(ValueError):
            add_compound(session, "test", "CCO")
        record = add_compound(session, "乙醇", "CCO", confirmed=True)
        record_id = record.id
    with initialize_database(path)() as session:
        assert session.get(Compound, record_id).formula == "C2H6O"


def test_atomic_import_no_recognized_sheet(tmp_path):
    path = tmp_path / "unrecognized.xlsx"
    book = openpyxl.Workbook()
    book.active.append(["unrecognized", "payload"])
    book.save(path)
    factory = initialize_database(tmp_path / "db.sqlite")
    with pytest.raises(ValueError):
        import_workbook(path, factory, tmp_path / "archive")
    with factory() as session:
        assert session.scalar(select(func.count()).select_from(ImportBatch)) == 0
