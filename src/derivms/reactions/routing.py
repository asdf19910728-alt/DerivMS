"""Select applicable rules without changing the user's atom order or cache keys."""
from derivms.chemistry.structure_parser import parse_smiles
from derivms.reactions.reaction_engine import connectivity
from derivms.reactions.reaction_registry import ReactionRule

Binding = tuple[ReactionRule, ReactionRule]


class SubstrateRoutes:
    def __init__(self, bindings: tuple[Binding, ...], reagent_id: str | None):
        self.unified = reagent_id == "3nph"
        ids = ("3nph", "3nph_edc") if self.unified else (reagent_id,)
        self.active = [pair for pair in bindings if pair[1].reagent_id in ids
                       and pair[1].executable and pair[1].status == "reviewed"]
        self.index: dict[str, list[Binding]] = {}
        self.blocked: set[str] = set()
        self.invalid = False
        for _, rule in bindings:
            if rule.reagent_id in ids and not (rule.status == "reviewed" and rule.executable):
                for entry in rule.substrates:
                    try:
                        self.blocked.add(connectivity(parse_smiles(entry["smiles"])))
                    except (ValueError, KeyError, TypeError, RuntimeError):
                        self.invalid = True
                        return
        if self.active:
            for pair in self.active:
                try:
                    graphs = {connectivity(parse_smiles(s["smiles"])) for s in pair[1].substrates}
                except (ValueError, KeyError, TypeError, RuntimeError):
                    self.invalid = True
                    self.index.clear()
                    return
                if not graphs:
                    self.invalid = True
                    self.index.clear()
                    return
                for graph in graphs:
                    self.index.setdefault(graph, []).append(pair)

    def select(self, smiles: str) -> list[Binding]:
        if self.invalid:
            raise ValueError("当前试剂的底物参考结构无效。")
        if not self.unified and len(self.active) <= 1 and not self.blocked:
            return self.active
        try:
            key = connectivity(parse_smiles(smiles))
        except (ValueError, RuntimeError):
            # Let the engine report the input error through normal row isolation.
            return self.active[:1]
        if self.unified and key in self.blocked:
            return []
        if key in self.index:
            return self.index[key]
        if key in self.blocked:
            return []
        if self.unified:
            return [pair for pair in self.active if pair[1].reagent_id == "3nph"]
        # A catalog reference always wins. Only explicitly enabled rules may
        # infer a new structure. The engine validates the scope and chemistry.
        inferred = [pair for pair in self.active if pair[1].generalization is not None]
        return inferred or self.active[:1]
