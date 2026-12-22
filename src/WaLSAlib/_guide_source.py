# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Read installed calling signatures without loading scientific dependencies."""
from __future__ import annotations

import ast
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path


@dataclass(frozen=True)
class Parameter:
    """One calling argument or configuration field."""

    name: str
    default: str
    annotation: str = ""
    kind: str = "positional or keyword"


@lru_cache(maxsize=None)
def source_tree(relative: str):
    """Parse one packaged source file; expressions are never evaluated."""
    root = Path(__file__).resolve().parent
    path = (root / relative).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Guide source must be inside WaLSAlib")
    return ast.parse(path.read_text(encoding="utf-8"))


def source_node(relative: str, symbol: str):
    node = source_tree(relative)
    for part in symbol.split("."):
        node = next(n for n in node.body
                    if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == part)
    return node


def _expression(value):
    return ast.unparse(value) if value is not None else "Required"


def parameters(relative: str, symbol: str):
    """Return every declared argument, preserving source defaults and kinds."""
    node = source_node(relative, symbol)
    if isinstance(node, ast.ClassDef):
        constructor = next((n for n in node.body
                            if isinstance(n, ast.FunctionDef) and n.name == "__init__"), None)
        if constructor is None:
            return tuple(Parameter(n.target.id, _expression(n.value),
                                   ast.unparse(n.annotation), "field")
                         for n in node.body
                         if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name))
        node = constructor
    args = node.args
    positional = [*args.posonlyargs, *args.args]
    defaults = [None] * (len(positional) - len(args.defaults)) + args.defaults
    result = []
    for i, (arg, default) in enumerate(zip(positional, defaults)):
        if arg.arg in {"self", "cls"}:
            continue
        result.append(Parameter(arg.arg, _expression(default),
                                _expression(arg.annotation) if arg.annotation else "",
                                "positional only" if i < len(args.posonlyargs) else "positional or keyword"))
    if args.vararg:
        result.append(Parameter("*" + args.vararg.arg, "Variable positional arguments",
                                _expression(args.vararg.annotation) if args.vararg.annotation else "", "variadic"))
    for arg, default in zip(args.kwonlyargs, args.kw_defaults):
        result.append(Parameter(arg.arg, _expression(default),
                                _expression(arg.annotation) if arg.annotation else "", "keyword only"))
    if args.kwarg:
        result.append(Parameter("**" + args.kwarg.arg, "Additional keyword arguments",
                                _expression(args.kwarg.annotation) if args.kwarg.annotation else "", "variadic"))
    return tuple(result)


def signature(relative: str, symbol: str, public_name: str):
    """Format the complete source signature, including keyword-only markers."""
    node = source_node(relative, symbol)
    if isinstance(node, ast.ClassDef):
        constructor = next((n for n in node.body
                            if isinstance(n, ast.FunctionDef) and n.name == "__init__"), None)
        if constructor is None:
            parts = [p.name + (": " + p.annotation if p.annotation else "")
                     + (" = " + p.default if p.default != "Required" else "")
                     for p in parameters(relative, symbol)]
            return public_name + "(" + ", ".join(parts) + ")"
        node = constructor
    args = ast.unparse(node.args)
    if args == "self":
        args = ""
    elif args.startswith("self, "):
        args = args[6:]
    return public_name + "(" + args + ")"


def summary(relative: str, symbol: str):
    """Return the first descriptive paragraph."""
    return (ast.get_docstring(source_node(relative, symbol)) or "").split("\n\n", 1)[0].replace("\n", " ")


def result_members(relative: str, symbol: str):
    """List data fields and documented properties of a result object."""
    node = source_node(relative, symbol)
    members = [(p.name, p.annotation) for p in parameters(relative, symbol)]
    for method in node.body:
        if isinstance(method, ast.FunctionDef) and any(
            isinstance(d, ast.Name) and d.id == "property" for d in method.decorator_list
        ):
            members.append((method.name, (ast.get_docstring(method) or "Property").split("\n", 1)[0]))
    return tuple(members)
