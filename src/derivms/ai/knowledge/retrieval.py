from sqlalchemy import select
from derivms.database.models import KnowledgeRecord
from derivms.compounds.compound_service import search_compounds, compound_dict
from derivms.functional_groups.patterns import load_patterns
from derivms.chemistry.exact_mass import calculate_mass
from derivms.chemistry.adduct_calculator import calculate_adducts
from derivms.reactions.reaction_registry import list_reagents
from derivms.ai.assistant.tool_router import ToolRouter, Tool, QueryInput, StructureInput


def build_local_tools(factory):
    def compounds(query=""):
        with factory() as session:
            return [compound_dict(r) for r in search_compounds(session, query, 30)]

    def knowledge(query="", kind=None):
        with factory() as session:
            statement = select(KnowledgeRecord).where(KnowledgeRecord.title.icontains(query, autoescape=True))
            if kind:
                statement = statement.where(KnowledgeRecord.kind == kind)
            return [{"id": r.id, "title": r.title, "kind": r.kind, "status": r.status,
                     "evidence_level": r.evidence_level, "payload": r.payload}
                    for r in session.scalars(statement.limit(30))]

    def unavailable(smiles):
        raise NotImplementedError("产物和连续反应预测将在 Phase 4/5 经规则验证后启用。")

    return ToolRouter({
        "compound_search": Tool(QueryInput, compounds),
        "functional_group_search": Tool(QueryInput, lambda query: [r for r in load_patterns()["groups"] if query.casefold() in (r["name"] + r["id"]).casefold()]),
        "reagent_search": Tool(QueryInput, lambda query: [r for r in list_reagents() if query.casefold() in (r["name"] + r["id"]).casefold()]),
        "reaction_rule_search": Tool(QueryInput, lambda query: knowledge(query, "reaction")),
        "exact_mass_calculator": Tool(StructureInput, calculate_mass),
        "adduct_calculator": Tool(StructureInput, calculate_adducts),
        "reaction_product_predictor": Tool(StructureInput, unavailable),
        "sequential_reaction_analyzer": Tool(StructureInput, unavailable),
        "literature_search": Tool(QueryInput, lambda query: knowledge(query, "literature")),
        "knowledge_base_search": Tool(QueryInput, knowledge),
    })
