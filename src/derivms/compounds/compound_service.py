from sqlalchemy import select, or_, Text
from derivms.database.models import Compound, SourceRow
from derivms.chemistry.structure_validator import inspect_structure
from derivms.functional_groups.detector import detect_groups


def structure_fields(smiles: str) -> dict:
    info = inspect_structure(smiles)
    return {"source_smiles": smiles, "canonical_smiles": info.canonical_smiles,
            "isomeric_smiles": info.isomeric_smiles, "formula": info.formula,
            "exact_mass": info.exact_mass, "average_mass": info.average_mass,
            "formal_charge": info.formal_charge, "inchi": info.inchi,
            "inchikey": info.inchikey, "stereo": info.stereo,
            "functional_groups": detect_groups(smiles), "structure_status": "valid",
            "issues": info.warnings}


def search_compounds(session, query: str = "", limit: int = 200):
    statement = select(Compound)
    if query.strip():
        term = query.strip().casefold()
        # SQLite lower() is ASCII-only; Chinese is unchanged and remains searchable.
        statement = statement.where(or_(*[
            column.icontains(term, autoescape=True) for column in
            (Compound.name, Compound.english_name, Compound.cas, Compound.hmdb_id,
             Compound.pubchem_cid, Compound.inchikey, Compound.isomeric_smiles)
        ], Compound.synonyms.cast(Text).icontains(term, autoescape=True)))
    return session.scalars(statement.order_by(Compound.id).limit(limit)).all()


def add_compound(session, name: str, smiles: str, confirmed: bool = False):
    if not name.strip() or not confirmed:
        raise ValueError("保存前必须填写名称并明确确认结构。")
    record = Compound(name=name.strip(), **structure_fields(smiles), source="manual",
                      review_status="structure_confirmed")
    session.add(record)
    session.flush()
    return record


def compound_dict(record):
    return {column.name: getattr(record, column.name) for column in Compound.__table__.columns}
