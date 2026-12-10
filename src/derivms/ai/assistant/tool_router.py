from dataclasses import dataclass
from typing import Callable
from pydantic import BaseModel, ConfigDict, Field


class QueryInput(BaseModel):
    model_config = ConfigDict(extra="forbid")
    query: str = Field(default="", max_length=500)


class StructureInput(BaseModel):
    model_config = ConfigDict(extra="forbid")
    smiles: str = Field(min_length=1, max_length=20000)


@dataclass(frozen=True)
class Tool:
    schema: type[BaseModel]
    function: Callable


class ToolRouter:
    """Explicit read-only allowlist; no eval, exec, dynamic imports or file writes."""
    def __init__(self, tools: dict[str, Tool]):
        self._tools = dict(tools)
        self.audit = []

    def invoke(self, name: str, arguments: dict):
        if name not in self._tools:
            raise PermissionError("未授权工具。")
        tool = self._tools[name]
        parsed = tool.schema.model_validate(arguments)
        result = tool.function(**parsed.model_dump())
        self.audit.append({"tool": name, "status": "success", "source": "local_python"})
        return result

    @property
    def names(self):
        return sorted(self._tools)
