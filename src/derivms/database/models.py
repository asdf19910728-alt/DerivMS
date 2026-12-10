from datetime import datetime, timezone
from sqlalchemy import ForeignKey, String, Text, JSON, UniqueConstraint
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column


def utc_now():
    return datetime.now(timezone.utc).isoformat()


class Base(DeclarativeBase):
    pass


class SchemaVersion(Base):
    __tablename__ = "schema_versions"
    version: Mapped[int] = mapped_column(primary_key=True)
    applied_at: Mapped[str] = mapped_column(default=utc_now)


class ImportBatch(Base):
    __tablename__ = "import_batches"
    id: Mapped[int] = mapped_column(primary_key=True)
    sha256: Mapped[str] = mapped_column(String(64), unique=True)
    filename: Mapped[str]
    archive_path: Mapped[str]
    metadata_json: Mapped[dict] = mapped_column(JSON, default=dict)
    created_at: Mapped[str] = mapped_column(default=utc_now)


class SourceRow(Base):
    __tablename__ = "source_rows"
    __table_args__ = (UniqueConstraint("batch_id", "sheet", "row_number"),)
    id: Mapped[int] = mapped_column(primary_key=True)
    batch_id: Mapped[int] = mapped_column(ForeignKey("import_batches.id"))
    sheet: Mapped[str]
    row_number: Mapped[int]
    raw_cells: Mapped[list] = mapped_column(JSON)


class Compound(Base):
    __tablename__ = "compounds"
    id: Mapped[int] = mapped_column(primary_key=True)
    source_row_id: Mapped[int | None] = mapped_column(ForeignKey("source_rows.id"), unique=True)
    name: Mapped[str]
    english_name: Mapped[str] = mapped_column(default="")
    synonyms: Mapped[list] = mapped_column(JSON, default=list)
    cas: Mapped[str] = mapped_column(default="")
    hmdb_id: Mapped[str] = mapped_column(default="")
    pubchem_cid: Mapped[str] = mapped_column(default="")
    source_smiles: Mapped[str] = mapped_column(Text, default="")
    canonical_smiles: Mapped[str] = mapped_column(Text, default="")
    isomeric_smiles: Mapped[str] = mapped_column(Text, default="")
    formula: Mapped[str] = mapped_column(default="")
    exact_mass: Mapped[float | None]
    average_mass: Mapped[float | None]
    formal_charge: Mapped[int | None]
    inchi: Mapped[str] = mapped_column(Text, default="")
    inchikey: Mapped[str] = mapped_column(default="")
    stereo: Mapped[list] = mapped_column(JSON, default=list)
    functional_groups: Mapped[dict] = mapped_column(JSON, default=dict)
    source: Mapped[str] = mapped_column(default="manual")
    structure_status: Mapped[str] = mapped_column(default="missing")
    review_status: Mapped[str] = mapped_column(default="pending")
    issues: Mapped[list] = mapped_column(JSON, default=list)
    created_at: Mapped[str] = mapped_column(default=utc_now)


class Project(Base):
    __tablename__ = "projects"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    payload: Mapped[dict] = mapped_column(JSON)
    created_at: Mapped[str] = mapped_column(default=utc_now)


class KnowledgeRecord(Base):
    __tablename__ = "knowledge_records"
    id: Mapped[int] = mapped_column(primary_key=True)
    kind: Mapped[str]
    title: Mapped[str]
    payload: Mapped[dict] = mapped_column(JSON, default=dict)
    status: Mapped[str] = mapped_column(default="draft")
    evidence_level: Mapped[str] = mapped_column(default="C")
    version: Mapped[int] = mapped_column(default=1)
    created_at: Mapped[str] = mapped_column(default=utc_now)


class Revision(Base):
    __tablename__ = "revisions"
    id: Mapped[int] = mapped_column(primary_key=True)
    record_id: Mapped[int] = mapped_column(ForeignKey("knowledge_records.id"))
    version: Mapped[int]
    payload: Mapped[dict] = mapped_column(JSON)
    created_at: Mapped[str] = mapped_column(default=utc_now)


class Conversation(Base):
    __tablename__ = "conversations"
    id: Mapped[int] = mapped_column(primary_key=True)
    provider: Mapped[str]
    messages: Mapped[list] = mapped_column(JSON)
    created_at: Mapped[str] = mapped_column(default=utc_now)

