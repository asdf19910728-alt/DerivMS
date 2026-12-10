from enum import Enum
from pydantic import BaseModel


class IdentifierType(str, Enum):
    NAME = "name"
    CAS = "cas"
    HMDB = "hmdb"
    PUBCHEM = "pubchem"
    SMILES = "smiles"


class IdentifierQuery(BaseModel):
    kind: IdentifierType
    value: str
