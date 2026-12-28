import json
from enum import Enum
from pathlib import Path
from typing import Any


def _to_json_friendly(value: Any) -> Any:
    # Same conventions the old YAML representers used: enums by name, paths as strings
    if isinstance(value, Enum):
        return value.name
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f'Object of type {type(value).__name__} is not JSON serializable')


def write_json(data: Any, out_file: Path, indent: int = 2):
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, 'w', encoding='utf-8') as out:
        json.dump(data, out, indent=indent, default=_to_json_friendly)


def read_json(in_file: Path) -> Any:
    with open(in_file, 'r', encoding='utf-8') as f:
        return json.load(f)
