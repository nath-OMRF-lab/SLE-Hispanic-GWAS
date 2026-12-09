#!/usr/bin/env python3
"""get_trait_type.py — Print the trait_type for a given trait name.

Reads configs/data.yaml via bioconfigme and prints "binary" or "quantitative".

Usage:
    python3 scripts/get_trait_type.py BJEUR
"""
import sys
import os

# Allow running from project root or scripts/ subdirectory
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "utils"))
from bioconfigme import get_trait_info

if len(sys.argv) < 2:
    print("Usage: get_trait_type.py <trait_name>", file=sys.stderr)
    sys.exit(1)

trait = sys.argv[1]
info = get_trait_info(trait)
print(info.get("trait_type", "binary"))
