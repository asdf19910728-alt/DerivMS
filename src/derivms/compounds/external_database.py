from typing import Protocol
from derivms.compounds.identifier_service import IdentifierQuery


class ExternalCompoundProvider(Protocol):
    def search(self, query: IdentifierQuery) -> list[dict]: ...


class DisabledExternalProvider:
    def search(self, query: IdentifierQuery) -> list[dict]:
        raise NotImplementedError("在线标识符检索尚未接入。可查询本地库或直接输入 SMILES。")
