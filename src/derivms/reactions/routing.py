"""Select applicable rules without changing the user's atom order or cache keys."""
from derivms.chemistry.structure_parser import parse_smiles
from derivms.reactions.reaction_engine import connectivity
from derivms.reactions.reaction_registry import ReactionRule

Binding = tuple[ReactionRule, ReactionRule]


class SubstrateRoutes:
    def __init__(self, bindings: tuple[Binding, ...], reagent_id: str | None):
        self.active = [pair for pair in bindings if pair[1].reagent_id == reagent_id
                       and pair[1].executable and pair[1].status == "reviewed"]
        self.index: dict[str, list[Binding]] = {}
        self.invalid = False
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
        if len(self.active) <= 1:
            return self.active
        try:
            key = connectivity(parse_smiles(smiles))
        except (ValueError, RuntimeError):
            # Let the engine report the input error through normal row isolation.
            return self.active[:1]
        # An unmatched graph needs only one definitive rejection. The engine
        # still checks membership, isotopes, charge, site and product itself.
        return self.index.get(key, self.active[:1])
