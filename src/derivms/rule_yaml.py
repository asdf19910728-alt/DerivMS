"""Shared safe parser for scientific rule files."""
import yaml


class UniqueRuleLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep=deep)
        if len(mapping) != len(node.value):
            raise ValueError("科研规则 YAML 包含重复字段，请检查版本及嵌套配置。")
        return mapping


def load_rule_yaml(text: str):
    try:
        return yaml.load(text, Loader=UniqueRuleLoader)
    except yaml.YAMLError as exc:
        raise ValueError("科研规则 YAML 无效。") from exc
