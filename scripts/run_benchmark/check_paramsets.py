# /// script
# requires-python = ">=3.10"
# dependencies = ["pyyaml"]
# ///
"""Check that the parameter set files are in step with the method components.

For full_paramsets.yaml: every method with `info.variants` is listed with all its variants (a
--paramsets file replaces the variants of the methods it lists, so a missing variant would not
run in full runs). For every paramsets file: each method exists and each parameter is an argument
of the method.

    uv run scripts/run_benchmark/check_paramsets.py
"""

import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
FILES = ["scripts/run_benchmark/full_paramsets.yaml", "scripts/run_benchmark/ci_paramsets.yaml"]

methods = {}
for config in sorted(ROOT.glob("src/methods/*/config.vsh.yaml")):
  c = yaml.safe_load(config.read_text())
  args = {a["name"].lstrip("-") for a in c.get("arguments", [])}
  for group in c.get("argument_groups", []):
    args |= {a["name"].lstrip("-") for a in group.get("arguments", [])}
  methods[c["name"]] = {"args": args, "variants": (c.get("info") or {}).get("variants") or {}}

errors = []
for name in FILES:
  paramsets = yaml.safe_load((ROOT / name).read_text()) or {}
  for method, sets in paramsets.items():
    if method not in methods:
      errors.append(f"{name}: unknown method '{method}'")
      continue
    for ps, args in (sets or {}).items():
      for arg in args or {}:
        if arg not in methods[method]["args"]:
          errors.append(f"{name}: {method}.{ps}: '{arg}' is not an argument of {method}")
  if name.endswith("full_paramsets.yaml"):
    for method, m in methods.items():
      missing = set(m["variants"]) - set(paramsets.get(method) or {})
      if missing:
        errors.append(f"{name}: {method} lacks its variants {sorted(missing)}")
    # the header names the methods that run with their defaults; every method is listed or named
    text = (ROOT / name).read_text()
    header = " ".join(line.lstrip("# ") for line in text.splitlines() if line.startswith("#"))
    named = header.split("run once with their defaults:")[-1].split(".")[0].replace(",", " ").split()
    for method in sorted(set(methods) - set(paramsets) - set(named)):
      errors.append(f"{name}: {method} is neither listed nor named among the methods run with their defaults")
    for method in sorted(set(named) & set(paramsets)):
      errors.append(f"{name}: {method} is listed and also named among the methods run with their defaults")

print("\n".join(errors) if errors else f"Parameter sets in step with {len(methods)} methods")
sys.exit(1 if errors else 0)
